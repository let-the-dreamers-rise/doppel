// The browser and the Python package must write the same G-code from the same scan.
// Usage: node test/parity.mjs [python]   (python needs the doppel package's dependencies)
import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { mkdtempSync, readFileSync, readdirSync, statSync } from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { assemble, readDicom } from "../src/dicom.js";
import { bodyMask, dither, layerIndex, prepare } from "../src/engine.js";
import { SETTINGS, place, write } from "../src/u1.js";
import { check } from "../src/check.js";

const root = new URL("../..", import.meta.url).pathname, python = process.argv[2] ?? "python3";
const tmp = mkdtempSync(join(tmpdir(), "doppel-"));
const read = (p) => { const b = readFileSync(p); return readDicom(b.buffer.slice(b.byteOffset, b.byteOffset + b.length)); };
const files = (p) => statSync(p).isDirectory() ? readdirSync(p, { recursive: true }).map((f) => join(p, f)).filter((f) => statSync(f).isFile()) : [p];

function js(path, { crop = null, slab } = {}) {
  const scan = assemble(files(path).map(read));
  const vol = prepare(scan.slices, scan.cols, scan.rows, scan.pixelMm, crop);
  return write(dither(vol, layerIndex(scan.slices.length, slab ?? scan.sliceMm, SETTINGS.layerMm)), vol.footprint);
}
function py(path, args) {
  const out = join(tmp, "py.gcode");
  execFileSync(python, ["-m", "doppel.cli", "make", path, "-o", out, ...args], { cwd: root });
  return readFileSync(out, "utf8");
}
function same(name, path, options, args) {
  const { chunks } = js(path, options), a = chunks.join("").split("\n"), b = py(path, args).split("\n");
  const i = a.findIndex((l, k) => l !== b[k]);
  assert.ok(i < 0 && a.length === b.length, `${name}: line ${i + 1}: "${a[i]}" vs "${b[i]}"`);
  assert.deepEqual(check(chunks).problems, []);
  console.log(`ok  ${name}: ${a.length.toLocaleString()} identical lines`);
}

const sample = join(root, "web/sample-spine.dcm");
same("whole slice", sample, { slab: 3 }, ["--slab-mm", "3"]);
same("cropped slice", sample, { slab: 1, crop: { x: 30, y: 40, w: 60, h: 50 } }, ["--slab-mm", "1", "--crop", "30,40,60,50"]);

// Two synthetic series, one with large pixels (split) and one with small ones (averaged).
for (const px of [0.97, 0.21]) {
  const dir = join(tmp, `series-${px}`);
  execFileSync(python, ["tests/synthetic.py", dir, String(px)], { cwd: root });
  same(`3-slice series, ${px} mm pixels`, dir, {}, []);
}

// A series whose slices don't say where they lie: both take the slice thickness and say so.
const bare = join(tmp, "bare");
execFileSync(python, ["-c", `import sys, pathlib, pydicom
sys.path.insert(0, "tests")
import synthetic
synthetic.write(sys.argv[1], 0.7)
for k, f in enumerate(sorted(pathlib.Path(sys.argv[1]).iterdir())):
    ds = pydicom.dcmread(f); del ds.ImagePositionPatient; ds.InstanceNumber = 3 - k; ds.save_as(f, enforce_file_format=True)`, bare], { cwd: root });
same("3-slice series without positions", bare, {}, []);
assert.match(assemble(files(bare).map(read)).notes.join(), /2\.0 mm apart/);

// The checker has to notice trouble.
const good = js(sample, { slab: 1 }).chunks.join("");
assert.match(check([good.replace(/G0 X\d+/, "G0 X999")]).problems.join(), /off the bed/);
assert.match(check([good.replace("PRINT_END", "")]).problems.join(), /never turned off/);
assert.match(check([good.replace(/M10[49].*\n/g, "")]).problems.join(), /cold/);
assert.match(check([good.replace(/F\d+/, "F0")]).problems.join(), /no speed/);
assert.throws(() => place(400, 100, true), /doesn't fit/);

// The mask keeps the body and drops the couch, but keeps air pockets inside the body.
const w = 12, h = 10, hu = new Float32Array(w * h).fill(-1000);
for (let y = 1; y < 7; y++) for (let x = 2; x < 10; x++) hu[y * w + x] = 40;
hu[3 * w + 5] = -1000;
for (let x = 0; x < 12; x++) hu[9 * w + x] = 100;
const mask = bodyMask({ hu, w, h });
assert.equal(mask[3 * w + 5], 1); assert.equal(mask[9 * w + 3], 0); assert.equal(mask.reduce((a, b) => a + b), 48);
assert.throws(() => readDicom(new ArrayBuffer(500)), /isn't a DICOM/);
console.log("ok  checker, bed fit, body mask, bad files");
