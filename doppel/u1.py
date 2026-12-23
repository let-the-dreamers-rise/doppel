"""Snapmaker U1 G-code: machine limits, start, tool-change and end sequences, and the writer.

The start, tool-change and end sequences follow Snapmaker's own U1 (0.4 nozzle) profile, dated
2026-01-28, from github.com/Snapmaker/OrcaSlicer (resources/profiles, AGPL-3.0). The limits come
from that profile and from lava/printer.cfg in github.com/Snapmaker/u1-klipper.
"""
import math
from dataclasses import dataclass

import numpy as np

BED = (0.5, 1.0, 270.5, 271.0)      # printable x0, y0, x1, y1 (mm)
MAX_Z_MM = 270.05
MAX_NOZZLE_C, MAX_BED_C = 300, 100
MARGIN_MM = 8.0
PURGE_LINE_Y_MM = 4.0               # the start code draws its purge line at y = 1
TOWER_GAP_MM = 8.0
TOWER_WIDTH_MM = 30.0
TOWER_LINES = 10                    # lines per toolhead per layer
TOWER_LINE_MM = 0.5
FILAMENT_AREA = math.pi * (1.75 / 2) ** 2

START = """PRINT_START
DEFECT_DETECTION_START
SET_PRINT_STATS_INFO TOTAL_LAYER={layers} CURRENT_LAYER=0
TIMELAPSE_START
M140 S{bed}
M104 T{first} S140
M204 S10000
G28 X Y
T{first}
G90
DEFECT_DETECTION_DETECT_BED
SM_PRINT_CHECK_SWITCH_EXTRUDER
SM_PRINT_EXTRUDER_PREHEAT EXTRUDER=1 TEMP=140
SM_PRINT_AUTO_FEED EXTRUDER=0
SM_PRINT_FLOW_CALIBRATE EXTRUDER=0
SM_PRINT_EXTRUDER_PREHEAT EXTRUDER=2 TEMP=140
SM_PRINT_AUTO_FEED EXTRUDER=1
SM_PRINT_FLOW_CALIBRATE EXTRUDER=1
SM_PRINT_EXTRUDER_PREHEAT EXTRUDER=3 TEMP=140
SM_PRINT_AUTO_FEED EXTRUDER=2
SM_PRINT_FLOW_CALIBRATE EXTRUDER=2
SM_PRINT_AUTO_FEED EXTRUDER=3
SM_PRINT_FLOW_CALIBRATE EXTRUDER=3
M104 S0 T0 A0
M104 S0 T1 A0
M104 S0 T2 A0
M104 S0 T3 A0
M104 T{first} S{t90}
T{first}
M106 S255
M106 P2 S0
MOVE_TO_DISCARD_FILAMENT_POSITION
M109 T{first} S{t90}
ROUGHLY_CLEAN_NOZZLE_WITH_DISCARD
MOVE_TO_XY_IDLE_POSITION_EXTRUDER
G28 Z I140 J140
DETECT_BED_PLATE
G90
G0 Z5 F10000
MOVE_TO_DISCARD_FILAMENT_POSITION
M109 S{t50}
ROUGHLY_CLEAN_NOZZLE
MOVE_TO_XY_IDLE_POSITION_EXTRUDER
FINELY_CLEAN_NOZZLE_STAGE_1
M104 S{t90}
G0 Z5 F10000
MOVE_TO_DISCARD_FILAMENT_POSITION
ROUGHLY_CLEAN_NOZZLE
MOVE_TO_XY_IDLE_POSITION_EXTRUDER
FINELY_CLEAN_NOZZLE_STAGE_2
M106 S255
M109 S{t90}
M190 S{bed}
M107 P2
G90
G0 Z5 F10000
G28 Z
BED_MESH_CALIBRATE PROBE_COUNT=11,11
G90
G1 Z1.5
G0 X85 Y1 Z2 F18000
M109 S{temp}
G1 Z0.2
M83
G1 X185 E15 F360
G1 Z1.5
G90
M106 S0"""

END = """M83
G1 E-1.500 F1800
PRINT_END
TIMELAPSE_STOP"""


@dataclass
class PrintSettings:
    layer_mm: float = 0.2
    base_layers: int = 2                    # solid PLA under the phantom: bed grip, one piece
    base_tool: int = 1
    # Flow per toolhead, held constant while the speed sets the line width. TPU 95A's limit in
    # Snapmaker's profile is 3.2.
    flow_mm3_s: tuple = (3.0, 5.0, 4.0, 4.0)
    speed_mm_s: tuple = (8.0, 100.0)
    first_layer_mm_s: float = 25.0
    travel_mm_s: float = 300.0
    temps_c: tuple = (230, 220, 220, 220)
    bed_c: int = 50
    # Shorter hops stay unretracted: they cross infill, and pulling the same bit of filament
    # back at every isolated cell would grind it.
    retract_over_mm: float = 5.0
    retract_mm: tuple = (1.0, 1.5, 1.5, 1.5)
    toolchange_retract_mm: tuple = (6.0, 10.0, 10.0, 10.0)
    toolchange_s: float = 12.0              # for the time estimate only


def place(width_mm, depth_mm, tower):
    """Centre the phantom, and the prime tower beside or behind it, on the bed.

    Returns ((x, y) of the phantom, (x, y) of the tower or None); raises if they don't fit."""
    x0, y0, x1, y1 = BED
    x0, x1, y0, y1 = x0 + MARGIN_MM, x1 - MARGIN_MM, y0 + PURGE_LINE_Y_MM + MARGIN_MM, y1 - MARGIN_MM
    bed_w, bed_d = x1 - x0, y1 - y0
    tower_d = 4 * TOWER_LINES * TOWER_LINE_MM
    if not tower:
        if width_mm <= bed_w and depth_mm <= bed_d:
            return (x0 + (bed_w - width_mm) / 2, y0 + (bed_d - depth_mm) / 2), None
    else:
        w = width_mm + TOWER_GAP_MM + TOWER_WIDTH_MM
        if w <= bed_w and max(depth_mm, tower_d) <= bed_d:
            ox = x0 + (bed_w - w) / 2
            return ((ox, y0 + (bed_d - depth_mm) / 2),
                    (ox + width_mm + TOWER_GAP_MM, y0 + (bed_d - tower_d) / 2))
        d = depth_mm + TOWER_GAP_MM + tower_d
        if max(width_mm, TOWER_WIDTH_MM) <= bed_w and d <= bed_d:
            oy = y0 + (bed_d - d) / 2
            return ((x0 + (bed_w - width_mm) / 2, oy),
                    (x0 + (bed_w - TOWER_WIDTH_MM) / 2, oy + depth_mm + TOWER_GAP_MM))
    raise ValueError(f"The phantom is {width_mm:.0f} x {depth_mm:.0f} mm and doesn't fit the "
                     f"U1's {BED[2] - BED[0]:.0f} mm bed with its prime tower. Crop it smaller.")


def _mm(v, digits=3):
    """Round half up, as the web app does (Python's own formatting rounds ties to even)."""
    k = 10 ** digits
    return f"{math.floor(v * k + 0.5) / k:.{digits}f}"


class _Writer:
    def __init__(self, st):
        self.st, self.out = st, []
        self.x = self.y = 0.0
        self.tool, self.z = None, 0.0
        self.owed = {}                       # filament each toolhead has pulled back (mm)
        self.seconds, self.mm = 0.0, [0.0] * 4

    def travel(self, x, y, always_retract=False):
        d = math.hypot(x - self.x, y - self.y)
        if d < 1e-6:
            return
        hop = always_retract or d > self.st.retract_over_mm
        if hop:
            r = self.st.retract_mm[self.tool]
            if self.owed.get(self.tool, 0.0) == 0.0:
                self.out.append(f"G1 E-{_mm(r)} F1800")
                self.owed[self.tool] = r
                self.seconds += r / 30
            self.out.append(f"G1 Z{_mm(self.z + 0.4)} F1200")
        self.out.append(f"G0 X{_mm(x)} Y{_mm(y)} F{self.st.travel_mm_s * 60:.0f}")
        self.seconds += d / self.st.travel_mm_s
        self.x, self.y = x, y
        if hop:
            self.out.append(f"G1 Z{_mm(self.z)} F1200")
            self.seconds += 0.04
            self.prime()

    def prime(self):
        r = self.owed.get(self.tool, 0.0)
        if r:
            self.out.append(f"G1 E{_mm(r)} F1800")
            self.owed[self.tool] = 0.0
            self.seconds += r / 30

    def line(self, x, y, area, speed):
        d = math.hypot(x - self.x, y - self.y)
        e = area * d / FILAMENT_AREA
        self.out.append(f"G1 X{_mm(x)} Y{_mm(y)} E{_mm(e, 5)} F{math.floor(speed * 60 + 0.5)}")
        self.mm[self.tool] += e
        self.seconds += d / speed
        self.x, self.y = x, y

    def change(self, t, first_use, fan):
        st = self.st
        r = st.toolchange_retract_mm[self.tool] - self.owed.get(self.tool, 0.0)
        self.out += [f"G1 E-{_mm(r)} F1800", "G91", "G1 Z1.5 F1800", "G90",
                     f"G1 F{st.travel_mm_s * 60:.0f}", f"M109 S{st.temps_c[t]} T{t}", "M400", f"T{t}"]
        self.owed[self.tool] = st.toolchange_retract_mm[self.tool]
        if first_use:
            self.out.append(f"SM_PRINT_PREEXTRUDE_FILAMENT INDEX={t}")
        self.out += ["G90", "M83", f"M106 S{fan}"]
        self.tool = t
        self.seconds += st.toolchange_s


def write(tool, rate, cell_mm, st=None, footprint=None, names=("T0", "T1", "T2", "T3")):
    """G-code for a dithered phantom. Returns (text, info).

    footprint is the (y, x) mask that the solid base covers; by default every used cell.
    info: minutes, filament_mm per toolhead, tool_changes, layers, size_mm, origin_mm."""
    st = st or PrintSettings()
    L, Y, X = tool.shape
    if footprint is None:
        footprint = (tool >= 0).any(axis=0)
    if not (tool >= 0).any():
        raise ValueError("There is nothing to print here: every voxel is air.")
    h = st.layer_mm
    total = L + st.base_layers
    if total * h > MAX_Z_MM:
        raise ValueError(f"The phantom would be {total * h:.0f} mm tall; the U1 prints up to 270 mm.")

    # Each layer as (tool map, rate map), solid base first; the active toolhead goes first.
    base_tool = np.where(footprint, st.base_tool, -1).astype(np.int8)
    base_rate = np.where(footprint, 1.0, 0.0)
    maps = [(base_tool, base_rate)] * st.base_layers + list(zip(tool, rate))
    order, active = [], None
    for m, _ in maps:
        ts = [t for t in range(4) if (m == t).any()]
        if active in ts:
            ts.remove(active)
            ts.insert(0, active)
        order.append(ts)
        active = ts[-1] if ts else active
    flat = [t for ts in order for t in ts]
    changing = [i for i, ts in enumerate(order) if len(ts) > 1
                or (ts and i and any(order[:i]) and ts[0] != [t for p in order[:i] for t in p][-1])]
    last_change = max(changing, default=-1)
    first = flat[0]
    origin, tower = place(X * cell_mm, Y * cell_mm, last_change >= 0)

    w = _Writer(st)
    temp = st.temps_c[first]
    w.out += START.format(layers=total, bed=st.bed_c, first=first, temp=temp,
                          t90=temp - 90, t50=temp - 50).split("\n")
    w.tool, w.x, w.y = first, 185.0, 1.0
    used, changes = {first}, 0
    line_area = TOWER_LINE_MM * h

    def tower_slot(slot, speed):
        ty = tower[1] + slot * TOWER_LINES * TOWER_LINE_MM
        w.travel(tower[0], ty + TOWER_LINE_MM / 2, always_retract=True)
        for n in range(TOWER_LINES):
            y = ty + (n + 0.5) * TOWER_LINE_MM
            if n:
                w.line(w.x, y, line_area, speed)
            w.line(tower[0] + (TOWER_WIDTH_MM if n % 2 == 0 else 0.0), y, line_area, speed)

    for i, (m, r) in enumerate(maps):
        w.z = (i + 1) * h
        fan = 0 if i == 0 else 204
        w.out += [";LAYER_CHANGE", f";Z:{_mm(w.z)}", "G92 E0", "TIMELAPSE_TAKE_FRAME",
                  "DEFECT_DETECTION_DETECT", f"SET_PRINT_STATS_INFO TOTAL_LAYER={total} CURRENT_LAYER={i + 1}",
                  f"M106 S{fan}", f"G1 Z{_mm(w.z)} F1200"]
        for n, t in enumerate(order[i]):
            if t != w.tool:
                w.change(t, t not in used, fan)
                used.add(t)
                changes += 1
            w.out.append(f"; toolhead {t} {names[t]}")
            slow = st.first_layer_mm_s if i == 0 else st.speed_mm_s[1]
            if i <= last_change:
                # Every slot is filled on every layer so the tower never prints over a gap.
                slots = [t] + ([s for s in range(4) if s not in order[i]] if n == 0 else [])
                for s in slots:
                    tower_slot(s, min(slow, st.flow_mm3_s[t] / line_area))
            _raster(w, m, r, t, i % 2 == 1, cell_mm, origin, slow)
    w.out += END.split("\n")

    minutes = w.seconds / 60
    head = ["; DOPPEL phantom for the Snapmaker U1 (0.4 mm nozzles)",
            "; Research phantom, not a medical device. Not yet run on a physical U1.",
            f"; size {X * cell_mm:.1f} x {Y * cell_mm:.1f} x {total * h:.1f} mm, cell {cell_mm:.3f} mm, layer {h} mm",
            f"; printing time about {minutes:.0f} min after start-up, {changes} tool changes",
            "; filament used [mm] = " + ", ".join(f"{v:.0f}" for v in w.mm)]
    info = dict(minutes=minutes, filament_mm=w.mm, tool_changes=changes, layers=total,
                size_mm=(X * cell_mm, Y * cell_mm, total * h), origin_mm=origin)
    return "\n".join(head + w.out) + "\n", info


def _raster(w, m, r, t, along_y, cell, origin, max_speed):
    """One toolhead's lines of one layer. Layers alternate between x and y so that thin lines
    cross and hold each other; the line width in a cell is its fill times the cell size."""
    st = w.st
    if along_y:
        m, r = m.T, r.T
    A, B = m.shape
    o_line, o_cross = (origin[1], origin[0]) if along_y else origin
    rows = np.flatnonzero((m == t).any(axis=1))
    for n, a in enumerate(rows):
        row, fill = m[a].tolist(), r[a].tolist()
        c = o_cross + (a + 0.5) * cell
        fwd = n % 2 == 0
        b = 0 if fwd else B - 1
        step = 1 if fwd else -1
        while 0 <= b < B:
            if row[b] != t:
                b += step
                continue
            start, f = b, fill[b]
            while 0 <= b < B and row[b] == t and fill[b] == f:
                b += step
            p0 = o_line + (start if fwd else start + 1) * cell
            p1 = o_line + (b if fwd else b + 1) * cell
            area = f * cell * st.layer_mm
            speed = min(max(st.flow_mm3_s[t] / area, st.speed_mm_s[0]), max_speed)
            w.travel(*((c, p0) if along_y else (p0, c)))
            w.prime()
            w.line(*((c, p1) if along_y else (p1, c)), area, speed)
