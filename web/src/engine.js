// DOPPEL engine in the browser. It shares the solver's tables with the Python package and ports
// its toolpath steps line for line; test/parity.mjs checks that both write the same G-code.
import T from "./tables.json" with { type: "json" };
import { solve } from "./solve.js";

export const FILAMENTS = T.filaments;
const N = T.fractions.length, F = FILAMENTS.length;
const CELL_MM = [0.4, 0.8], MIN_RATE = 0.15, BODY_HU = -500;
const stock = Float64Array.from(T.fractions.flat());
let fractions = stock, filMu = T.fil_mu;       // of the filaments in use, calibrated or not
export const COUPON = { pad: 15, gap: 5, cell: 0.5, height: 9.6, fills: [1, 0.6, 0.3] };
const index = (h) => Math.max(0, Math.min(N - 1, Math.floor(h + 0.5) - T.hu0));

// Use filaments that print at these shares of their built-in densities; null for the built-in ones.
export function setDensity(density) {
  fractions = density ? Float64Array.from(solve(density).flat()) : stock;
  filMu = density ? T.fil_mu.map((row) => row.map((v, k) => v * density[k])) : T.fil_mu;
}

// The calibration print, dithered like a phantom: toolheads along x, fills along y (doppel/calibrate.py).
export function coupon(layerMm = 0.2) {
  const { pad, gap, cell, height, fills } = COUPON, step = pad + gap;
  const w = Math.round((gap + step * F) / cell), h = Math.round((gap + step * fills.length) / cell), layers = Math.round(height / layerMm), n = w * h;
  const tool = new Int8Array(n * layers).fill(-1), rate = new Float64Array(n * layers);
  for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) {
    const u = x * cell - gap, v = y * cell - gap;
    if (u >= 0 && v >= 0 && u % step < pad && v % step < pad) { tool[y * w + x] = Math.floor(u / step); rate[y * w + x] = fills[Math.floor(v / step)]; }
  }
  for (let l = 1; l < layers; l++) { tool.copyWithin(l * n, 0, n); rate.copyWithin(l * n, 0, n); }
  return { tool, rate, layers, w, h, cell, footprint: new Uint8Array(n).fill(1) };
}

// Split or average CT pixels until a print cell is 0.4 to 0.8 mm.
export function resample({ hu, w, h }, pixelMm) {
  const [lo, hi] = CELL_MM;
  if (pixelMm > hi) {
    const k = Math.ceil(pixelMm / hi), out = new Float64Array(w * k * h * k);
    for (let y = 0; y < h * k; y++) for (let x = 0; x < w * k; x++) out[y * w * k + x] = hu[Math.floor(y / k) * w + Math.floor(x / k)];
    return { hu: out, w: w * k, h: h * k, cell: pixelMm / k };
  }
  if (pixelMm < lo) {
    const k = Math.ceil(lo / pixelMm), W = Math.floor(w / k), H = Math.floor(h / k), out = new Float64Array(W * H);
    for (let y = 0; y < H; y++) for (let x = 0; x < W; x++) {
      let s = 0;
      for (let j = 0; j < k; j++) for (let i = 0; i < k; i++) s += hu[(y * k + j) * w + x * k + i];
      out[y * W + x] = s / (k * k);
    }
    return { hu: out, w: W, h: H, cell: pixelMm * k };
  }
  return { hu, w, h, cell: pixelMm };
}

function flood(open, w, h, seeds, mark) {
  const stack = [...seeds];
  let count = 0;
  while (stack.length) {
    const p = stack.pop();
    if (!open[p] || mark[p]) continue;
    mark[p] = 1; count++;
    const x = p % w;
    if (x > 0) stack.push(p - 1);
    if (x < w - 1) stack.push(p + 1);
    if (p >= w) stack.push(p - w);
    if (p < w * (h - 1)) stack.push(p + w);
  }
  return count;
}

// The body above -500 HU with its holes filled: the largest region and any at least half its size
// (a second leg), without the CT couch.
export function bodyMask({ hu, w, h }) {
  const n = w * h, solid = new Uint8Array(n), seen = new Uint8Array(n);
  for (let i = 0; i < n; i++) solid[i] = hu[i] > BODY_HU ? 1 : 0;
  const parts = [];
  for (let i = 0; i < n; i++) if (solid[i] && !seen[i]) parts.push({ at: i, size: flood(solid, w, h, [i], seen) });
  const body = new Uint8Array(n);
  if (!parts.length) return body;
  const most = parts.reduce((m, p) => Math.max(m, p.size), 0);
  for (const p of parts) if (2 * p.size >= most) flood(solid, w, h, [p.at], body);
  const open = body.map((v) => 1 - v), outside = new Uint8Array(n), edge = [];
  for (let x = 0; x < w; x++) edge.push(x, (h - 1) * w + x);
  for (let y = 0; y < h; y++) edge.push(y * w, y * w + w - 1);
  flood(open, w, h, edge, outside);
  return outside.map((v) => 1 - v);
}

// Crop, resample and mask CT slices. Without a crop, the empty border is trimmed.
export function prepare(slices, cols, rows, pixelMm, crop) {
  const c = crop ?? { x: 0, y: 0, w: cols, h: rows };
  let out = slices.map((hu) => {
    const cut = new Float32Array(c.w * c.h);
    for (let y = 0; y < c.h; y++) cut.set(hu.subarray((c.y + y) * cols + c.x, (c.y + y) * cols + c.x + c.w), y * c.w);
    const s = resample({ hu: cut, w: c.w, h: c.h }, pixelMm);
    s.mask = bodyMask(s);
    return s;
  });
  const { w, h, cell } = out[0];
  const foot = new Uint8Array(w * h);
  for (const s of out) for (let i = 0; i < foot.length; i++) foot[i] |= s.mask[i];
  let x0 = w, x1 = -1, y0 = h, y1 = -1;
  for (let i = 0; i < foot.length; i++) if (foot[i]) {
    const x = i % w, y = (i - x) / w;
    x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y);
  }
  if (x1 < 0) throw new Error("No tissue here: every voxel is air. Pick another slice or region.");
  if (crop) return { slices: out, footprint: foot, w, h, cell, x0: 0, y0: 0 };
  const W = x1 - x0 + 1, H = y1 - y0 + 1;
  const trim = (a, Type) => { const b = new Type(W * H); for (let y = 0; y < H; y++) for (let x = 0; x < W; x++) b[y * W + x] = a[(y + y0) * w + x + x0]; return b; };
  out = out.map((s) => ({ hu: trim(s.hu, Float64Array), mask: trim(s.mask, Uint8Array), w: W, h: H, cell }));
  return { slices: out, footprint: trim(foot, Uint8Array), w: W, h: H, cell, x0, y0 };
}

export function layerIndex(count, sliceMm, layerMm) {
  const layers = Math.max(1, Math.round((count * sliceMm) / layerMm));
  return Array.from({ length: layers }, (_, l) => Math.floor(Math.min(((l + 0.5) * layerMm) / sliceMm, count - 1e-9)));
}

// One toolhead per cell by error diffusion over cells, lines and layers.
export function dither(vol, layerOf) {
  const { w: X, h: Y } = vol, L = layerOf.length, n = X * Y;
  const tool = new Int8Array(L * n).fill(-1), rate = new Float64Array(L * n);
  const down = new Float64Array(n * F), want = new Float64Array(F), err = new Float64Array(F);
  for (let l = 0; l < L; l++) {
    const s = vol.slices[layerOf[l]], line = new Float64Array(X * F);
    for (let y = 0; y < Y; y++) {
      err.fill(0);
      for (let x = 0; x < X; x++) {
        const p = y * X + x;
        if (!s.mask[p]) continue;
        const k = index(s.hu[p]) * F;
        let total = 0;
        for (let f = 0; f < F; f++) total += fractions[k + f];
        if (total < MIN_RATE) continue;
        let best = 0;
        for (let f = 0; f < F; f++) {
          want[f] = fractions[k + f] / total + err[f] + line[x * F + f] + down[p * F + f];
          if (want[f] > want[best]) best = f;
        }
        want[best] -= 1;
        for (let f = 0; f < F; f++) { err[f] = 0.5 * want[f]; line[x * F + f] = 0.3 * want[f]; down[p * F + f] = 0.2 * want[f]; }
        tool[l * n + p] = best;
        rate[l * n + p] = Math.round(Math.min(total, 1) * 1e4) / 1e4;
      }
    }
  }
  return { tool, rate, layers: L, w: X, h: Y, cell: vol.cell };
}

export function blur(a, X, Y, sigma) {
  const r = Math.ceil(3 * sigma);
  if (r === 0) return a;
  const k = Array.from({ length: 2 * r + 1 }, (_, i) => Math.exp(-((i - r) ** 2) / (2 * sigma * sigma)));
  const sum = k.reduce((s, v) => s + v, 0);
  const tmp = new Float32Array(a.length), out = new Float32Array(a.length);
  for (let y = 0; y < Y; y++) for (let x = 0; x < X; x++) {
    let v = 0;
    for (let i = -r; i <= r; i++) v += k[i + r] * a[y * X + Math.min(X - 1, Math.max(0, x + i))];
    tmp[y * X + x] = v / sum;
  }
  for (let y = 0; y < Y; y++) for (let x = 0; x < X; x++) {
    let v = 0;
    for (let i = -r; i <= r; i++) v += k[i + r] * tmp[Math.min(Y - 1, Math.max(0, y + i)) * X + x];
    out[y * X + x] = v / sum;
  }
  return out;
}

// CT number that this slice should read at 80 (s = 0) or 120 kVp (s = 1).
export const target = (hu, s) => T.target[index(hu)][s];

// First-order CT numbers of the dithered print at 80 (s = 0) or 120 kVp (s = 1): the slab's mean, as a
// scanner with this blur would show it.
export function predicted(d, s, sigmaMm = 0.5) {
  const n = d.w * d.h, mu = new Float32Array(n);
  for (let l = 0; l < d.layers; l++) for (let p = 0; p < n; p++) { const t = d.tool[l * n + p]; if (t >= 0) mu[p] += (d.rate[l * n + p] * filMu[s][t]) / d.layers; }
  return blur(mu, d.w, d.h, sigmaMm / d.cell).map((v) => 1000 * (v / T.mu_water[s] - 1));
}

// First-order CT error (HU) of the dithered print and of a one-filament print at both voltages:
// the slab's mean, with print and patient blurred alike (sigma in mm) for the scanner's resolution.
export function errors(slice, d, sigmaMm = 0.5) {
  const n = d.w * d.h, sigma = sigmaMm / d.cell, out = { doppel: [], single: [] };
  for (let s = 0; s < 2; s++) {
    const print = new Float32Array(n), dD = new Float32Array(n), dS = new Float32Array(n);
    for (let l = 0; l < d.layers; l++) for (let p = 0; p < n; p++) {
      const t = d.tool[l * n + p];
      if (t >= 0) print[p] += (d.rate[l * n + p] * filMu[s][t]) / d.layers;
    }
    for (let p = 0; p < n; p++) {
      if (!slice.mask[p]) continue;
      const k = index(slice.hu[p]);
      dD[p] = 1000 * (print[p] / T.mu_water[s] - 1) - T.target[k][s];
      dS[p] = T.single[k][s] - T.target[k][s];
    }
    out.doppel.push(blur(dD, d.w, d.h, sigma)); out.single.push(blur(dS, d.w, d.h, sigma));
  }
  return out;
}

export function regionStats(slice, err) {
  return [["Soft tissue", -150, 150], ["Spongy bone", 150, 600], ["Dense bone", 600, Infinity]].map(([name, lo, hi]) => {
    const r = { name, n: 0, single: [0, 0], doppel: [0, 0], singleAbs: [0, 0], doppelAbs: [0, 0] };
    for (let i = 0; i < slice.hu.length; i++) {
      if (!slice.mask[i] || slice.hu[i] < lo || slice.hu[i] >= hi) continue;
      r.n++;
      for (let s = 0; s < 2; s++) for (const k of ["single", "doppel"]) { r[k][s] += err[k][s][i]; r[k + "Abs"][s] += Math.abs(err[k][s][i]); }
    }
    for (const k of ["single", "doppel", "singleAbs", "doppelAbs"]) for (let s = 0; s < 2; s++) r[k][s] /= r.n || 1;
    return r;
  });
}
