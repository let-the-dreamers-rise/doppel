// Compare a scan of the print with the plan: find how it lies in the scanner, then take the difference.
import { bodyMask, blur, target } from "./engine.js";

const AIR = -1000, BLUR_MM = 0.5, COARSE_MM = 2, FINE_MM = 1, KEEP = 6, MARGIN_MM = 6, EDGE_MM = 2;
export const REGIONS = [["Air and lung", -Infinity, -150], ["Soft tissue", -150, 150], ["Spongy bone", 150, 600], ["Dense bone", 600, Infinity]];

function sample({ hu, w, h }, x, y) {
  const i = Math.floor(x), j = Math.floor(y), u = x - i, v = y - j;
  const at = (a, b) => (a < 0 || b < 0 || a >= w || b >= h ? AIR : hu[b * w + a]);
  return (1 - v) * ((1 - u) * at(i, j) + u * at(i + 1, j)) + v * ((1 - u) * at(i, j + 1) + u * at(i + 1, j + 1));
}

// Average down to about `mm` per pixel. x and y of a pixel's middle stay (i + 0.5) * px from the corner.
function shrink(im, mm) {
  const k = Math.max(1, Math.round(mm / im.px)), w = Math.floor(im.w / k), h = Math.floor(im.h / k), hu = new Float32Array(w * h);
  for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) {
    let s = 0;
    for (let j = 0; j < k; j++) for (let i = 0; i < k; i++) s += im.hu[(y * k + j) * im.w + x * k + i];
    hu[y * w + x] = s / (k * k);
  }
  return { hu, w, h, px: im.px * k };
}

function centre(im) {
  const m = bodyMask(im);
  let n = 0, x = 0, y = 0;
  for (let i = 0; i < m.length; i++) if (m[i]) { n++; x += (i % im.w) + 0.5; y += Math.floor(i / im.w) + 0.5; }
  return n ? [(x / n) * im.px, (y / n) * im.px] : null;
}

// Where a point of the plan (mm) lies in the scan (mm): turned about the plan's middle, maybe mirrored, then moved.
const move = ({ angle, flip, x, y }, mid) => {
  const c = Math.cos(angle), s = Math.sin(angle);
  return (px, py) => { const a = flip * (px - mid[0]), b = py - mid[1]; return [x + c * a - s * b, y + s * a + c * b]; };
};

// Correlation of plan and scan over the plan and a margin of air around it.
function match(plan, scan, pose, mid) {
  const to = move(pose, mid), m = Math.ceil(MARGIN_MM / plan.px);
  let n = 0, a = 0, b = 0, aa = 0, bb = 0, ab = 0;
  for (let y = -m; y < plan.h + m; y++) for (let x = -m; x < plan.w + m; x++) {
    const p = x < 0 || y < 0 || x >= plan.w || y >= plan.h ? AIR : plan.hu[y * plan.w + x];
    const [u, v] = to((x + 0.5) * plan.px, (y + 0.5) * plan.px), q = sample(scan, u / scan.px - 0.5, v / scan.px - 0.5);
    n++; a += p; b += q; aa += p * p; bb += q * q; ab += p * q;
  }
  const d = (n * aa - a * a) * (n * bb - b * b);
  return d > 0 ? (n * ab - a * b) / Math.sqrt(d) : 0;
}

function refine(plan, scan, pose, mid, steps, until) {
  let best = { ...pose, score: match(plan, scan, pose, mid) }, [turn, shift] = steps;
  while (shift > until) {
    let moved = false;
    for (const [key, step] of [["angle", turn], ["x", shift], ["y", shift]]) for (const sign of [1, -1]) {
      const next = { ...best, [key]: best[key] + sign * step }, score = match(plan, scan, next, mid);
      if (score > best.score) { best = { ...next, score }; moved = true; break; }
    }
    if (!moved) { turn /= 2; shift /= 2; }
  }
  return best;
}

// Correlation inside the body, away from its edges and from air; 1 for a print too even to tell
// (under 40 HU of contrast).
function inside(plan, want, got) {
  const r = Math.ceil(EDGE_MM / plan.cell), { w, h } = plan;
  const deep = (i) => { const x = i % w, y = Math.floor(i / w); return x >= r && y >= r && x < w - r && y < h - r && [0, -r, r, -r * w, r * w].every((o) => want[i + o] > -200); };
  let n = 0, a = 0, b = 0, aa = 0, bb = 0, ab = 0;
  for (let i = 0; i < want.length; i++) if (deep(i)) { const p = want[i], q = got[i] || 0; n++; a += p; b += q; aa += p * p; bb += q * q; ab += p * q; }
  if (!n) return 1;
  const va = aa / n - (a / n) ** 2, vb = bb / n - (b / n) ** 2;
  return va < 40 ** 2 ? 1 : (ab / n - (a / n) * (b / n)) / Math.sqrt(va * vb || Infinity);
}

// Find the print in a scan and compare the two.
// plan: one slice of prepare() ({ hu, mask, w, h, cell }). scan: assemble()'s result. voltage: 0 for 80 kVp, 1 for 120.
// Returns { slice, pose, score, want, got, diff, stats }, images on the plan's grid with NaN outside the body.
export function compare(plan, scan, voltage, onlySlice = null) {
  const n = plan.w * plan.h;
  // Blurred like the scan of the print is by its scanner, so that sharp edges don't count as errors.
  const want = blur(Float32Array.from(plan.hu, (h, i) => (plan.mask[i] ? target(h, voltage) : AIR)), plan.w, plan.h, BLUR_MM / plan.cell);
  const ref = { hu: want, w: plan.w, h: plan.h, px: plan.cell }, mid = centre(ref);
  const image = (i) => ({ hu: scan.slices[i], w: scan.cols, h: scan.rows, px: scan.pixelMm });
  const rough = shrink(ref, COARSE_MM);
  const search = (i) => {
    const s = shrink(image(i), COARSE_MM), c = centre(s);
    if (!c) return null;
    const starts = [];
    for (const flip of [1, -1]) for (let a = 0; a < 360; a += 5) { const pose = { angle: (a * Math.PI) / 180, flip, x: c[0], y: c[1] }; starts.push({ ...pose, score: match(rough, s, pose, mid) }); }
    starts.sort((p, q) => q.score - p.score);
    return starts.slice(0, KEEP).map((p) => refine(rough, s, p, mid, [0.05, 2], 0.4)).sort((p, q) => q.score - p.score)[0];
  };
  // In a series, look for the pose in the middle slice, then for the slice that fits best in that pose.
  let slice = onlySlice ?? scan.slices.length >> 1, pose = search(slice);
  if (!pose) throw new Error("There is nothing but air in this scan.");
  if (onlySlice === null && scan.slices.length > 1) {
    let best = pose.score;
    scan.slices.forEach((_, i) => { const score = match(rough, shrink(image(i), COARSE_MM), pose, mid); if (score > best) { best = score; slice = i; } });
    pose = search(slice) ?? pose;
  }
  pose = refine(shrink(ref, FINE_MM), shrink(image(slice), FINE_MM), pose, mid, [0.02, 0.8], 0.04);
  pose.angle = Math.atan2(Math.sin(pose.angle), Math.cos(pose.angle));
  const full = image(slice), to = move(pose, mid), got = new Float32Array(n).fill(NaN), diff = new Float32Array(n).fill(NaN);
  // A scanner pixel larger or smaller than a print cell: average the scan over the cell.
  const k = Math.max(1, Math.round(plan.cell / full.px));
  for (let i = 0; i < n; i++) {
    if (!plan.mask[i]) continue;
    let s = 0;
    for (let b = 0; b < k; b++) for (let a = 0; a < k; a++) {
      const [u, v] = to(((i % plan.w) + (a + 0.5) / k) * plan.cell, (Math.floor(i / plan.w) + (b + 0.5) / k) * plan.cell);
      s += sample(full, u / full.px - 0.5, v / full.px - 0.5);
    }
    got[i] = s / (k * k); diff[i] = got[i] - want[i];
  }
  // The outline alone can match by chance, so the inside has to match as well.
  if (inside(plan, want, got) < 0.65) throw new Error("This scan doesn't look like the print. Check that the same scan, region and slice are open under Try it.");
  const stats = REGIONS.map(([name, lo, hi]) => {
    let c = 0, bias = 0, abs = 0, near = 0;
    for (let i = 0; i < n; i++) if (plan.mask[i] && plan.hu[i] >= lo && plan.hu[i] < hi) { c++; bias += diff[i]; abs += Math.abs(diff[i]); near += Math.abs(diff[i]) <= 50 ? 1 : 0; }
    return { name, n: c, bias: bias / (c || 1), abs: abs / (c || 1), near: near / (c || 1) };
  }).filter((r) => r.n);
  return { slice, pose, score: pose.score, want, got, diff, stats };
}

export const toCSV = (stats, kvp) => ["region,cells,bias_hu,mean_abs_error_hu,share_within_50_hu,kvp", ...stats.map((r) => [r.name, r.n, r.bias.toFixed(1), r.abs.toFixed(1), r.near.toFixed(3), kvp].join(","))].join("\n") + "\n";
