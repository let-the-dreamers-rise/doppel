// Snapmaker U1 G-code writer: the port of doppel/u1.py. Start and end code come from the tables.
import T from "./tables.json" with { type: "json" };

export const BED = [0.5, 1, 270.5, 271], MAX_Z_MM = 270.05;
export const FILAMENT_AREA = Math.PI * (1.75 / 2) ** 2;
const MARGIN = 8, PURGE_Y = 4, GAP = 8, TOWER_W = 30, TOWER_LINES = 10, TOWER_LINE = 0.5;
export const SETTINGS = {
  layerMm: 0.2, baseLayers: 2, baseTool: 1, flow: [3, 5, 4, 4], minSpeed: 8, maxSpeed: 100, firstSpeed: 25, travel: 300,
  temps: [230, 220, 220, 220], bed: 50, retractOver: 5, retract: [1, 1.5, 1.5, 1.5], swapRetract: [6, 10, 10, 10], swapSeconds: 12,
};

export function place(width, depth, tower) {
  const x0 = BED[0] + MARGIN, x1 = BED[2] - MARGIN, y0 = BED[1] + PURGE_Y + MARGIN, y1 = BED[3] - MARGIN;
  const bedW = x1 - x0, bedD = y1 - y0, towerD = 4 * TOWER_LINES * TOWER_LINE;
  if (!tower) {
    if (width <= bedW && depth <= bedD) return [[x0 + (bedW - width) / 2, y0 + (bedD - depth) / 2], null];
  } else {
    const w = width + GAP + TOWER_W;
    if (w <= bedW && Math.max(depth, towerD) <= bedD) {
      const ox = x0 + (bedW - w) / 2;
      return [[ox, y0 + (bedD - depth) / 2], [ox + width + GAP, y0 + (bedD - towerD) / 2]];
    }
    const d = depth + GAP + towerD;
    if (Math.max(width, TOWER_W) <= bedW && d <= bedD) {
      const oy = y0 + (bedD - d) / 2;
      return [[x0 + (bedW - width) / 2, oy], [x0 + (bedW - TOWER_W) / 2, oy + depth + GAP]];
    }
  }
  const e = new Error(`The phantom is ${width.toFixed(0)} x ${depth.toFixed(0)} mm and doesn't fit the U1's 270 mm bed with its prime tower. Crop it smaller.`);
  e.code = "too-big";
  throw e;
}

// Round half up, as doppel/u1.py does.
const mm = (v, digits = 3) => { const k = 10 ** digits; return (Math.floor(v * k + 0.5) / k).toFixed(digits); };

class Writer {
  constructor(st) {
    this.st = st; this.out = []; this.chunks = [];
    this.x = 0; this.y = 0; this.z = 0; this.tool = null;
    this.owed = {}; this.seconds = 0; this.mm = [0, 0, 0, 0];
  }

  push(...lines) {
    for (const l of lines) this.out.push(l);
    if (this.out.length > 50000) { this.chunks.push(this.out.join("\n")); this.out = []; }
  }

  travel(x, y, always = false) {
    const d = Math.hypot(x - this.x, y - this.y);
    if (d < 1e-6) return;
    const hop = always || d > this.st.retractOver;
    if (hop) {
      const r = this.st.retract[this.tool];
      if (!this.owed[this.tool]) { this.push(`G1 E-${mm(r)} F1800`); this.owed[this.tool] = r; this.seconds += r / 30; }
      this.push(`G1 Z${mm(this.z + 0.4)} F1200`);
    }
    this.push(`G0 X${mm(x)} Y${mm(y)} F${(this.st.travel * 60).toFixed(0)}`);
    this.seconds += d / this.st.travel;
    this.x = x; this.y = y;
    if (hop) { this.push(`G1 Z${mm(this.z)} F1200`); this.seconds += 0.04; this.prime(); }
  }

  prime() {
    const r = this.owed[this.tool];
    if (r) { this.push(`G1 E${mm(r)} F1800`); this.owed[this.tool] = 0; this.seconds += r / 30; }
  }

  line(x, y, area, speed) {
    const d = Math.hypot(x - this.x, y - this.y), e = (area * d) / FILAMENT_AREA;
    this.push(`G1 X${mm(x)} Y${mm(y)} E${mm(e, 5)} F${Math.floor(speed * 60 + 0.5)}`);
    this.mm[this.tool] += e; this.seconds += d / speed; this.x = x; this.y = y;
  }

  change(t, firstUse, fan) {
    const st = this.st, full = st.swapRetract[this.tool], r = full - (this.owed[this.tool] ?? 0);
    this.push(`G1 E-${mm(r)} F1800`, "G91", "G1 Z1.5 F1800", "G90", `G1 F${(st.travel * 60).toFixed(0)}`, `M109 S${st.temps[t]} T${t}`, "M400", `T${t}`);
    this.owed[this.tool] = full;
    if (firstUse) this.push(`SM_PRINT_PREEXTRUDE_FILAMENT INDEX=${t}`);
    this.push("G90", "M83", `M106 S${fan}`);
    this.tool = t; this.seconds += st.swapSeconds;
  }
}

const uses = (tool, off, n, t) => { for (let i = off; i < off + n; i++) if (tool[i] === t) return true; return false; };

// G-code for a dithered phantom: { chunks, info }. Join the chunks for the whole text.
export function write(d, footprint, st = SETTINGS) {
  const { w: X, h: Y, cell } = d, n = X * Y, h = st.layerMm, total = d.layers + st.baseLayers;
  if (!d.tool.some((t) => t >= 0)) throw new Error("There is nothing to print here: every voxel is air.");
  if (total * h > MAX_Z_MM) throw new Error(`The phantom would be ${(total * h).toFixed(0)} mm tall; the U1 prints up to 270 mm.`);

  // The solid base comes first; the active toolhead goes first in every layer.
  const baseTool = Int8Array.from(footprint, (v) => (v ? st.baseTool : -1)), baseRate = Float64Array.from(footprint, (v) => (v ? 1 : 0));
  const maps = [];
  for (let i = 0; i < st.baseLayers; i++) maps.push([baseTool, baseRate]);
  for (let l = 0; l < d.layers; l++) maps.push([d.tool.subarray(l * n, (l + 1) * n), d.rate.subarray(l * n, (l + 1) * n)]);
  let active = null, last = null, lastChange = -1;
  const order = maps.map(([m], i) => {
    let ts = [0, 1, 2, 3].filter((t) => uses(m, 0, n, t));
    if (ts.includes(active)) ts = [active, ...ts.filter((t) => t !== active)];
    if (ts.length) {
      if (ts.length > 1 || (last !== null && ts[0] !== last)) lastChange = i;
      active = last = ts[ts.length - 1];
    }
    return ts;
  });
  const first = order.find((ts) => ts.length)[0];
  const [origin, tower] = place(X * cell, Y * cell, lastChange >= 0);

  const w = new Writer(st), temp = st.temps[first];
  const fill = { layers: total, bed: st.bed, first, temp, t90: temp - 90, t50: temp - 50 };
  w.push(...T.start.replace(/\{(\w+)\}/g, (_, k) => fill[k]).split("\n"));
  w.tool = first; w.x = 185; w.y = 1;
  const used = new Set([first]), lineArea = TOWER_LINE * h;
  let changes = 0;
  const towerSlot = (slot, speed) => {
    const ty = tower[1] + slot * TOWER_LINES * TOWER_LINE;
    w.travel(tower[0], ty + TOWER_LINE / 2, true);
    for (let k = 0; k < TOWER_LINES; k++) {
      const y = ty + (k + 0.5) * TOWER_LINE;
      if (k) w.line(w.x, y, lineArea, speed);
      w.line(tower[0] + (k % 2 === 0 ? TOWER_W : 0), y, lineArea, speed);
    }
  };
  maps.forEach(([m, r], i) => {
    w.z = (i + 1) * h;
    const fan = i === 0 ? 0 : 204;
    w.push(";LAYER_CHANGE", `;Z:${mm(w.z)}`, "G92 E0", "TIMELAPSE_TAKE_FRAME", "DEFECT_DETECTION_DETECT",
      `SET_PRINT_STATS_INFO TOTAL_LAYER=${total} CURRENT_LAYER=${i + 1}`, `M106 S${fan}`, `G1 Z${mm(w.z)} F1200`);
    order[i].forEach((t, k) => {
      if (t !== w.tool) { w.change(t, !used.has(t), fan); used.add(t); changes++; }
      w.push(`; toolhead ${t} ${T.filaments[t].name}`);
      const slow = i === 0 ? st.firstSpeed : st.maxSpeed;
      if (i <= lastChange) {
        const slots = [t, ...(k === 0 ? [0, 1, 2, 3].filter((s) => !order[i].includes(s)) : [])];
        for (const s of slots) towerSlot(s, Math.min(slow, st.flow[t] / lineArea));
      }
      raster(w, m, r, X, Y, t, i % 2 === 1, cell, origin, slow);
    });
  });
  w.push(...T.end.split("\n"));
  const minutes = w.seconds / 60, size = [X * cell, Y * cell, total * h];
  const head = ["; DOPPEL phantom for the Snapmaker U1 (0.4 mm nozzles)",
    "; Research phantom, not a medical device. Not yet run on a physical U1.",
    `; size ${size.map((v) => v.toFixed(1)).join(" x ")} mm, cell ${cell.toFixed(3)} mm, layer ${h} mm`,
    `; printing time about ${minutes.toFixed(0)} min after start-up, ${changes} tool changes`,
    "; filament used [mm] = " + w.mm.map((v) => v.toFixed(0)).join(", ")].join("\n");
  const chunks = [head, ...w.chunks, w.out.join("\n")].map((c) => c + "\n");
  return { chunks, info: { minutes, filamentMm: w.mm, toolChanges: changes, layers: total, sizeMm: size } };
}

// One toolhead's lines of one layer, along x or along y on alternate layers.
function raster(w, m, r, X, Y, t, alongY, cell, origin, maxSpeed) {
  const st = w.st, A = alongY ? X : Y, B = alongY ? Y : X;
  const at = alongY ? (a, b) => b * X + a : (a, b) => a * X + b;
  const oLine = origin[alongY ? 1 : 0], oCross = origin[alongY ? 0 : 1];
  let row = 0;
  for (let a = 0; a < A; a++) {
    let any = false;
    for (let b = 0; b < B && !any; b++) any = m[at(a, b)] === t;
    if (!any) continue;
    const fwd = row++ % 2 === 0, step = fwd ? 1 : -1, c = oCross + (a + 0.5) * cell;
    let b = fwd ? 0 : B - 1;
    while (b >= 0 && b < B) {
      if (m[at(a, b)] !== t) { b += step; continue; }
      const start = b, f = r[at(a, b)];
      while (b >= 0 && b < B && m[at(a, b)] === t && r[at(a, b)] === f) b += step;
      const p0 = oLine + (fwd ? start : start + 1) * cell, p1 = oLine + (fwd ? b : b + 1) * cell;
      const area = f * cell * st.layerMm, speed = Math.min(Math.max(st.flow[t] / area, st.minSpeed), maxSpeed);
      if (alongY) w.travel(c, p0); else w.travel(p0, c);
      w.prime();
      if (alongY) w.line(c, p1, area, speed); else w.line(p1, c, area, speed);
    }
  }
}
