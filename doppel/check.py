"""Static check of U1 G-code: replays every move and reports what the printer would refuse.

It knows the U1's limits and command names, not its physics, so a clean report is no
substitute for a test print."""
import re
from dataclasses import dataclass, field

from .u1 import BED, FILAMENT_AREA, MAX_BED_C, MAX_NOZZLE_C, MAX_Z_MM

MIN_EXTRUDE_C = 170                 # min_extrude_temp in printer.cfg
MAX_FLOW_MM3_S = 15.0
MAX_SPEED_MM_S = 500.0
MACROS = set("""PRINT_START DEFECT_DETECTION_START SET_PRINT_STATS_INFO TIMELAPSE_START
DEFECT_DETECTION_DETECT_BED SM_PRINT_CHECK_SWITCH_EXTRUDER SM_PRINT_EXTRUDER_PREHEAT
SM_PRINT_AUTO_FEED SM_PRINT_FLOW_CALIBRATE MOVE_TO_DISCARD_FILAMENT_POSITION
ROUGHLY_CLEAN_NOZZLE_WITH_DISCARD ROUGHLY_CLEAN_NOZZLE MOVE_TO_XY_IDLE_POSITION_EXTRUDER
DETECT_BED_PLATE FINELY_CLEAN_NOZZLE_STAGE_1 FINELY_CLEAN_NOZZLE_STAGE_2 BED_MESH_CALIBRATE
SM_PRINT_PREEXTRUDE_FILAMENT TIMELAPSE_TAKE_FRAME DEFECT_DETECTION_DETECT PRINT_END
TIMELAPSE_STOP""".split())
CODES = {"G0", "G1", "G28", "G90", "G91", "G92", "M82", "M83", "M104", "M106", "M107", "M109",
         "M140", "M190", "M204", "M400"}
WORD = re.compile(r"([A-Z])([+-]?\d*\.?\d+)")


@dataclass
class Report:
    problems: list = field(default_factory=list)
    lines: int = 0
    moves: int = 0
    tool_changes: int = 0
    extruded_mm: list = field(default_factory=lambda: [0.0] * 4)
    x: list = field(default_factory=lambda: [1e9, -1e9])
    y: list = field(default_factory=lambda: [1e9, -1e9])
    max_z: float = 0.0
    max_flow: float = 0.0

    @property
    def ok(self):
        return not self.problems


def check(text):
    r = Report()
    pos = {"X": 0.0, "Y": 0.0, "Z": 0.0}
    absolute, homed, tool, feed = True, False, None, 1500.0
    temp, bed = [0.0] * 4, 0.0
    pulled = [0.0] * 4
    ended = False

    def bad(n, msg):
        if len(r.problems) < 50:
            r.problems.append(f"line {n}: {msg}")

    for n, raw in enumerate(text.splitlines(), 1):
        line = raw.split(";", 1)[0].strip()
        r.lines = n
        if not line:
            continue
        cmd = line.split()[0]
        if cmd in MACROS:
            ended |= cmd == "PRINT_END"
            continue
        if re.fullmatch(r"T\d+", cmd):
            t = int(cmd[1:])
            if t > 3:
                bad(n, f"toolhead {t} doesn't exist")
                continue
            r.tool_changes += tool is not None and t != tool
            tool = t
            continue
        if cmd not in CODES:
            bad(n, f"unknown command {cmd}")
            continue
        if cmd == "G28":
            homed = True
            continue
        a = {k: float(v) for k, v in WORD.findall(line[len(cmd):])}
        if cmd == "G90":
            absolute = True
        elif cmd == "G91":
            absolute = False
        elif cmd == "G92" and a.keys() & {"X", "Y", "Z"}:
            bad(n, "G92 moves the origin, so later positions can't be checked")
        elif cmd in ("M104", "M109"):
            t = int(a.get("T", tool if tool is not None else 0))
            if not 0 <= t <= 3:
                bad(n, f"toolhead {t} doesn't exist")
                continue
            temp[t] = a.get("S", 0.0)
            if temp[t] > MAX_NOZZLE_C:
                bad(n, f"nozzle at {temp[t]:.0f} C, the limit is {MAX_NOZZLE_C} C")
        elif cmd in ("M140", "M190"):
            bed = a.get("S", 0.0)
            if bed > MAX_BED_C:
                bad(n, f"bed at {bed:.0f} C, the limit is {MAX_BED_C} C")
        elif cmd in ("G0", "G1"):
            r.moves += 1
            feed = a.get("F", feed)
            if feed / 60 > MAX_SPEED_MM_S:
                bad(n, f"speed {feed / 60:.0f} mm/s is over {MAX_SPEED_MM_S:.0f}")
            if feed <= 0:
                bad(n, "a move with no speed")
            new = {k: (a[k] if absolute else pos[k] + a[k]) if k in a else pos[k] for k in pos}
            if not homed:
                bad(n, "move before homing")
            dist = sum((new[k] - pos[k]) ** 2 for k in pos) ** 0.5
            pos = new
            if new["Z"] > MAX_Z_MM or new["Z"] < 0:
                bad(n, f"Z {new['Z']:.2f} is outside the printer")
            e = a.get("E", 0.0)
            if e:
                if tool is None or temp[tool] < MIN_EXTRUDE_C:
                    bad(n, f"extrusion with toolhead {tool} cold")
                    continue
                pulled[tool] = max(0.0, pulled[tool] - e)
                if e > 0 and dist > 0:
                    r.extruded_mm[tool] += e
                    if pulled[tool] > 1e-6:
                        bad(n, f"toolhead {tool} prints with {pulled[tool]:.1f} mm still retracted")
                    flow = e * FILAMENT_AREA * feed / 60 / dist
                    r.max_flow = max(r.max_flow, flow)
                    if flow > MAX_FLOW_MM3_S:
                        bad(n, f"flow {flow:.1f} mm3/s is over {MAX_FLOW_MM3_S:.0f}")
                    r.x = [min(r.x[0], new["X"]), max(r.x[1], new["X"])]
                    r.y = [min(r.y[0], new["Y"]), max(r.y[1], new["Y"])]
                    r.max_z = max(r.max_z, new["Z"])
            if not (BED[0] <= new["X"] <= BED[2] and BED[1] <= new["Y"] <= BED[3]) and a.keys() & {"X", "Y"}:
                bad(n, f"X{new['X']:.1f} Y{new['Y']:.1f} is off the bed")
    if not r.moves:
        r.problems.append("no moves in this file")
    if any(t > 0 for t in temp) and not ended:
        r.problems.append("the heaters are never turned off")
    return r
