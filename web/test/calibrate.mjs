// Calibrated filaments: the browser solves the same tables as Python and prints the same G-code.
// Usage: node test/calibrate.mjs [python]
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { mkdtempSync, readFileSync, rmSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";
import T from "../src/tables.json" with { type: "json" };
import { fromText, readPads, toText } from "../src/calibrate.js";
import { check } from "../src/check.js";
import { assemble, readDicom } from "../src/dicom.js";
import { coupon, dither, layerIndex, prepare, setDensity } from "../src/engine.js";
import { densities, expectedHu, solve } from "../src/solve.js";
import { write } from "../src/u1.js";

const root = new URL("../..", import.meta.url).pathname, python = process.argv[2] ?? "python3";
const dir = mkdtempSync(join(tmpdir(), "doppel-"));
const worst = (a, b) => Math.max(...a.flatMap((r, i) => r.map((v, k) => Math.abs(v - b[i][k]))));
try {
  assert.ok(worst(solve([1, 1, 1, 1]), T.fractions) < 1.5e-4);
  const density = [0.93, 0.97, 0.86, 1.06];
  const kvp = 120, readings = density.flatMap((d, t) => [1, 0.6, 0.3].map((f) => [t, f, expectedHu(t, f, kvp, d)]));
  densities(readings, kvp).forEach((d, t) => assert.ok(Math.abs(d - density[t]) < 1e-9));

  // Python reads the browser's calibration file and prints line for line what the browser prints.
  const file = join(dir, "c.json"), out = join(dir, "py.gcode"), csv = join(dir, "c.gcode");
  writeFileSync(file, toText({ kvp, readings }));
  assert.deepEqual(fromText(readFileSync(file, "utf8")), { kvp, readings });
  const table = JSON.parse(execFileSync(python, ["-c", `import sys, json; from doppel import calibrate; from doppel.solve import Solver
print(json.dumps(Solver(density=calibrate.load(sys.argv[1])).fractions.tolist()))`, file], { cwd: root, maxBuffer: 1e8 }));
  const off = worst(solve(density), table);
  assert.ok(off < 1.5e-4, `fractions differ by ${off}`);
  execFileSync(python, ["-m", "doppel.cli", "make", "web/sample-spine.dcm", "--slab-mm", "3", "--calibration", file, "-o", out], { cwd: root });
  setDensity(density);
  const b = readFileSync(join(root, "web/sample-spine.dcm")), scan = assemble([readDicom(b.buffer.slice(b.byteOffset, b.byteOffset + b.length))]);
  const vol = prepare(scan.slices, scan.cols, scan.rows, scan.pixelMm, null);
  const lines = (d, foot) => write(d, foot).chunks.join("").split("\n");
  assert.deepEqual(lines(dither(vol, layerIndex(1, 3, 0.2)), vol.footprint), readFileSync(out, "utf8").split("\n"));
  setDensity(null);

  execFileSync(python, ["-m", "doppel.cli", "coupon", "-o", csv], { cwd: root });
  const c = coupon();
  assert.deepEqual(lines(c, c.footprint), readFileSync(csv, "utf8").split("\n"));
  assert.deepEqual(check(write(c, c.footprint).chunks).problems, []);

  // A scan of the coupon, turned and mirrored: three taps find all twelve pads.
  for (const flip of [1, -1]) {
    const w = 300, h = 280, px = 0.5, a = 0.4, hu = new Float32Array(w * h).fill(-1000), n = c.w;
    const place = (x, y) => [150 + (flip * (x - 42.5) * Math.cos(a) - (y - 32.5) * Math.sin(a)) / px, 140 + (flip * (x - 42.5) * Math.sin(a) + (y - 32.5) * Math.cos(a)) / px];
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) {
      const dx = (x + 0.5 - 150) * px, dy = (y + 0.5 - 140) * px, u = flip * (dx * Math.cos(a) + dy * Math.sin(a)) + 42.5, v = -dx * Math.sin(a) + dy * Math.cos(a) + 32.5;
      const i = Math.floor(u / c.cell), j = Math.floor(v / c.cell);
      if (i < 0 || j < 0 || i >= n || j >= c.h) continue;
      const t = c.tool[j * n + i];
      if (t >= 0) hu[y * w + x] = expectedHu(t, c.rate[j * n + i], kvp, density[t]) + ((x * 7 + y * 13) % 21) - 10;
    }
    const taps = [place(12.5, 12.5), place(72.5, 12.5), place(12.5, 52.5)].map(([x, y]) => [x + 3, y - 2]);
    const got = densities(readPads({ hu, w, h, pixelMm: px }, taps).map((p) => [p.t, p.fill, p.hu]), kvp);
    got.forEach((d, t) => assert.ok(Math.abs(d - density[t]) < 0.005, `T${t}: ${d}`));
    // A 12-bit scan stops at 3071 HU: pads brighter than that are marked, and the rest still give the density.
    const clip = readPads({ hu: hu.map((v) => Math.min(v, 3071)), w, h, pixelMm: px }, taps), left = clip.filter((p) => !p.clipped);
    assert.deepEqual(clip.filter((p) => p.clipped).map((p) => [p.t, p.fill]), [[3, 1], [3, 0.6]]);
    assert.ok(Math.abs(densities(left.map((p) => [p.t, p.fill, p.hu]), kvp)[3] - density[3]) < 0.01);
    assert.throws(() => readPads({ hu, w, h, pixelMm: px }, [taps[0], taps[0], taps[2]]), /don't match/);
    assert.throws(() => readPads({ hu, w, h, pixelMm: px }, [[5, 5], [125, 5], [5, 85]].map(([x, y]) => [x - 20, y - 20])), /outside/);
  }
  assert.throws(() => fromText("{}"), /isn't a DOPPEL calibration/);
  assert.throws(() => fromText(toText({ kvp: 120, readings: [[1, 1, 3000]] })), /Check that reading/);
  console.log(`ok  calibration: tables within ${off.toExponential(0)} of Python, G-code and coupon identical, pads read from a turned scan`);
} finally { rmSync(dir, { recursive: true }); }
