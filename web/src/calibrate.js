// Calibration files and reading the coupon's scan. The file format is doppel/calibrate.py's.
import { COUPON, FILAMENTS } from "./engine.js";
import { DENSITY_RANGE, densities } from "./solve.js";

const CLIP_HU = 3071;      // where 12-bit scans stop
const FORMAT = "doppel-calibration";

export const toText = ({ kvp, readings }) => JSON.stringify({ format: FORMAT, version: 1, kvp, readings, density: densities(readings, kvp) }, null, 1);

export function fromText(text) {
  let c;
  try { c = JSON.parse(text); } catch { c = null; }
  if (c?.format !== FORMAT || !Array.isArray(c.readings) || !c.readings.length || !c.readings.every((r) => Array.isArray(r) && r.length === 3 && r.every(Number.isFinite))) throw new Error("This isn't a DOPPEL calibration file.");
  checkDensities(densities(c.readings, c.kvp));
  return { kvp: c.kvp, readings: c.readings };
}

export function checkDensities(d) {
  const t = d.findIndex((v) => !(v >= DENSITY_RANGE[0] && v <= DENSITY_RANGE[1]));
  if (t >= 0) throw new Error(`T${t} ${FILAMENTS[t].name} would print at ${Math.round(100 * d[t])}% of its usual density. Check that reading, and that the right filament was on that toolhead.`);
  return d;
}

// Middle of a pad on the coupon, in mm.
const middle = (t, j) => [t, j].map((k) => COUPON.gap + k * (COUPON.pad + COUPON.gap) + COUPON.pad / 2);

// The twelve pads of a scanned coupon from three taps (pixels): T0 at 100%, T3 at 100% and T0 at 30%.
// Returns [{ t, fill, hu, clipped, x, y, r }] with x, y and r in pixels; clipped: too bright for a 12-bit scan.
export function readPads({ hu, w, h, pixelMm }, [a, b, c]) {
  const last = COUPON.fills.length - 1, [p0, p1, p2] = [middle(0, 0), middle(3, 0), middle(0, last)];
  const u = [(b[0] - a[0]) / (p1[0] - p0[0]), (b[1] - a[1]) / (p1[0] - p0[0])], v = [(c[0] - a[0]) / (p2[1] - p0[1]), (c[1] - a[1]) / (p2[1] - p0[1])];
  const scale = [Math.hypot(...u) * pixelMm, Math.hypot(...v) * pixelMm], skew = (u[0] * v[0] + u[1] * v[1]) * pixelMm ** 2;
  if (scale.some((s) => !(s > 0.85 && s < 1.15)) || Math.abs(skew) > 0.2) throw new Error("The three taps don't match the coupon's size. Tap the middle of T0 at 100%, then T3 at 100%, then T0 at 30%.");
  const ranges12 = hu.every((v) => v <= CLIP_HU + 1);
  const r = (0.3 * COUPON.pad) / pixelMm, out = [];
  COUPON.fills.forEach((fill, j) => FILAMENTS.forEach((_, t) => {
    const [mx, my] = middle(t, j), dx = mx - p0[0], dy = my - p0[1], x = a[0] + u[0] * dx + v[0] * dy, y = a[1] + u[1] * dx + v[1] * dy;
    if (x - r < 0 || y - r < 0 || x + r > w || y + r > h) throw new Error("Part of the coupon is outside this image.");
    let n = 0, sum = 0, top = 0;
    for (let q = Math.floor(y - r); q <= y + r; q++) for (let p = Math.floor(x - r); p <= x + r; p++) {
      if (p < 0 || q < 0 || p >= w || q >= h || (p + 0.5 - x) ** 2 + (q + 0.5 - y) ** 2 > r * r) continue;
      const s = hu[q * w + p]; n++; sum += s; if (s >= CLIP_HU - 1) top++;
    }
    if (n < 5) throw new Error("This scan's pixels are too big to read 15 mm pads.");
    out.push({ t, fill, hu: sum / n, clipped: ranges12 && top > 0.02 * n, x, y, r });
  }));
  return out;
}
