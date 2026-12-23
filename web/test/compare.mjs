// A rescan that lies turned, moved and mirrored: the comparison has to find it and report the error put in.
// Usage: node test/compare.mjs [python]   (python needs pydicom and scikit-image, for the DICOM file and the twin CT)
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { mkdtempSync, readFileSync, rmSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { compare, toCSV } from "../src/compare.js";
import { assemble, readDicom, writeDicom } from "../src/dicom.js";
import { dither, layerIndex, predicted, prepare, target } from "../src/engine.js";

const root = new URL("../..", import.meta.url).pathname, python = process.argv[2] ?? "python3";
const read = (p) => { const b = readFileSync(p); return readDicom(b.buffer.slice(b.byteOffset, b.byteOffset + b.length)); };
const scan = assemble([read(join(root, "web/sample-spine.dcm"))]);
const plan = prepare(scan.slices, scan.cols, scan.rows, scan.pixelMm, null).slices[0];
plan.cell = scan.pixelMm;

// Lay the plan on a scanner table: offsets per region in HU, turn in radians, shift in mm, noise.
function lay({ angle, shift, flip, offset, noise = 12, px = 0.5, n = 320, voltage = 1 }) {
  const hu = new Float32Array(n * n), c = Math.cos(angle), s = Math.sin(angle), W = plan.w * plan.cell, H = plan.h * plan.cell;
  let seed = 7;
  for (let i = 0; i < n * n; i++) {
    const x = ((i % n) + 0.5 - n / 2) * px - shift[0], y = (Math.floor(i / n) + 0.5 - n / 2) * px - shift[1];
    const p = Math.floor((flip * (c * x + s * y) + W / 2) / plan.cell), q = Math.floor((-s * x + c * y + H / 2) / plan.cell), k = q * plan.w + p;
    seed = (seed * 16807) % 2147483647;
    const inside = p >= 0 && q >= 0 && p < plan.w && q < plan.h && plan.mask[k];
    hu[i] = (inside ? target(plan.hu[k], voltage) + offset(plan.hu[k]) : -1000) + noise * (seed / 1073741823 - 1);
  }
  return hu;
}
const wrap = (list, kvp = 120) => ({ rows: 320, cols: 320, pixelMm: 0.5, sliceMm: 3, kvp, notes: [], slices: list });
const offset = (h) => (h > 600 ? -80 : h > 150 ? 40 : h > -150 ? 10 : 0);
const name = (r, n) => r.stats.find((s) => s.name === n);
for (const [angle, shift, flip, voltage] of [[0, [0, 0], 1, 1], [1.9, [14, -9], 1, 1], [-0.7, [-11, 17], -1, 0], [3.1, [4, 4], -1, 1]]) {
  const r = compare(plan, wrap([lay({ angle, shift, flip, offset, voltage })]), voltage);
  assert.equal(r.pose.flip, flip);
  const turn = Math.atan2(Math.sin(r.pose.angle - angle), Math.cos(r.pose.angle - angle));
  assert.ok(Math.abs(turn) < 0.006, `turned by ${angle}: off by ${turn}`);
  assert.ok(Math.abs(name(r, "Soft tissue").bias - 10) < 6, `soft ${name(r, "Soft tissue").bias}`);
  assert.ok(Math.abs(name(r, "Spongy bone").bias - 40) < 10, `spongy ${name(r, "Spongy bone").bias}`);
}
// In a series, the slice that holds the print is found among empty and other ones.
const other = new Float32Array(320 * 320).fill(-1000);
for (let i = 0; i < other.length; i++) if (Math.hypot((i % 320) - 160, Math.floor(i / 320) - 160) < 70) other[i] = 60;
const print = lay({ angle: 0.5, shift: [5, 5], flip: 1, offset });
const found = compare(plan, wrap([other, other, print, other]), 1);
assert.equal(found.slice, 2);
assert.match(toCSV(found.stats, 120), /^region,.*\n[\s\S]*Soft tissue,\d+,1?\d\.\d,/);
assert.throws(() => compare(plan, wrap([new Float32Array(320 * 320).fill(-1000)]), 1), /nothing but air/);
assert.throws(() => compare(plan, wrap([other]), 1), /doesn't look like/);

// The predicted scan is a DICOM file that pydicom reads back, and that compares well with its own plan.
const d = dither({ ...plan, slices: [plan] }, layerIndex(1, 3, 0.2)), dir = mkdtempSync(join(tmpdir(), "doppel-"));
try {
  for (const [voltage, kvp] of [80, 120].entries()) {
    const hu = predicted(d, voltage), file = join(dir, `${kvp}.dcm`);
    writeFileSync(file, Buffer.from(await writeDicom({ hu, w: d.w, h: d.h, pixelMm: d.cell, sliceMm: 3, kvp, description: "DOPPEL predicted scan" }).arrayBuffer()));
    const out = JSON.parse(execFileSync(python, ["-c", `
import json, sys, pydicom
from pydicom.pixels import apply_rescale
d = pydicom.dcmread(sys.argv[1]); p = apply_rescale(d.pixel_array, d)
print(json.dumps([d.Modality, float(d.KVP), list(p.shape), [float(v) for v in d.PixelSpacing], str(d.PatientName), str(d.ImageType[0]), p.ravel()[::97].tolist()]))`, file], { encoding: "utf8" }));
    assert.deepEqual(out.slice(0, 6), ["CT", kvp, [d.h, d.w], [+d.cell.toFixed(6), +d.cell.toFixed(6)], "DOPPEL^SIMULATED", "DERIVED"]);
    out[6].forEach((v, i) => assert.equal(v, Math.max(-1024, Math.round(hu[i * 97]))));
    const r = compare(plan, assemble([read(file)]), voltage);
    assert.ok(r.pose.flip === 1 && Math.abs(r.pose.angle) < 0.01 && Math.abs(name(r, "Spongy bone").bias) < 12, JSON.stringify([r.pose, r.stats]));
  }
} finally { rmSync(dir, { recursive: true }); }
console.log("ok  rescans found turned, moved and mirrored; predicted scan reads back in pydicom");
