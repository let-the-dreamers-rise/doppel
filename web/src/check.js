// Static check of our own U1 G-code before it is offered for download (as doppel/check.py does).
import { BED, FILAMENT_AREA, MAX_Z_MM } from "./u1.js";

export function check(chunks) {
  const problems = [], pos = { X: 0, Y: 0, Z: 0 }, temp = [0, 0, 0, 0], pulled = [0, 0, 0, 0];
  let absolute = true, tool = null, feed = 1500, moves = 0, n = 0, ended = false, homed = false;
  const bad = (m) => problems.length < 50 && problems.push(`line ${n}: ${m}`);
  for (const chunk of chunks) for (const raw of chunk.split("\n")) {
    n++;
    const line = raw.split(";", 1)[0];
    if (line.startsWith("G0") || line.startsWith("G1 ")) {
      moves++;
      const a = {};
      for (const word of line.split(" ").slice(1)) a[word[0]] = parseFloat(word.slice(1));
      feed = a.F ?? feed;
      let dist = 0;
      for (const k of ["X", "Y", "Z"]) if (k in a) { const v = absolute ? a[k] : pos[k] + a[k]; dist += (v - pos[k]) ** 2; pos[k] = v; }
      dist = Math.sqrt(dist);
      if (Object.values(a).some(Number.isNaN)) bad("a move with a broken number");
      if (!homed) bad("move before homing");
      if (pos.Z < 0 || pos.Z > MAX_Z_MM) bad(`Z ${pos.Z.toFixed(2)} is outside the printer`);
      if (("X" in a || "Y" in a) && (pos.X < BED[0] || pos.X > BED[2] || pos.Y < BED[1] || pos.Y > BED[3])) bad(`X${pos.X.toFixed(1)} Y${pos.Y.toFixed(1)} is off the bed`);
      if (feed <= 0) bad("a move with no speed");
      if (feed / 60 > 500) bad(`speed ${(feed / 60).toFixed(0)} mm/s is over 500`);
      if (a.E) {
        if (tool === null || temp[tool] < 170) { bad(`extrusion with toolhead ${tool} cold`); continue; }
        pulled[tool] = Math.max(0, pulled[tool] - a.E);
        if (a.E > 0 && dist > 0) {
          if (pulled[tool] > 1e-6) bad(`toolhead ${tool} prints while still retracted`);
          const flow = (a.E * FILAMENT_AREA * feed) / 60 / dist;
          if (flow > 15) bad(`flow ${flow.toFixed(1)} mm3/s is over 15`);
        }
      }
    } else if (/^T\d/.test(line)) { tool = parseInt(line.slice(1), 10); if (tool > 3) bad(`toolhead ${tool} doesn't exist`); }
    else if (line.startsWith("M104") || line.startsWith("M109")) {
      const s = +(line.match(/S([\d.]+)/)?.[1] ?? 0), t = +(line.match(/T(\d)/)?.[1] ?? tool ?? 0);
      temp[t] = s;
      if (s > 300) bad(`nozzle at ${s} C, the limit is 300 C`);
    } else if (/^G92 .*[XYZ]/.test(line)) bad("G92 moves the origin, so later positions can't be checked");
    else if (line === "G90") absolute = true;
    else if (line === "G91") absolute = false;
    else if (line.startsWith("G28")) homed = true;
    else if (line === "PRINT_END") ended = true;
  }
  if (!ended) problems.push("the heaters are never turned off");
  return { moves, problems };
}
