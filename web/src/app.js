import { assemble, readDicom } from "./dicom.js";
import { FILAMENTS, dither, errors, layerIndex, prepare, regionStats } from "./engine.js";
import { BED, FILAMENT_AREA, SETTINGS } from "./u1.js";

const $ = (s) => document.querySelector(s);
const COLORS = ["#e9e4d8", "#4c6ef5", "#f59f00", "#ff5c5c"];
const PREVIEW_MM = 3;             // slab used for the on-screen plan of a series slice
const FIRST_CROP_MM = 120;
const state = { scan: null, crop: null, slice: 0, from: 0, to: 0, vol: null, d: null, err: null, kvp: 0, layer: 0, job: null };

const el = (tag, text, cls) => { const e = document.createElement(tag); if (text !== undefined) e.textContent = text; if (cls) e.className = cls; return e; };
const hex = (c) => [1, 3, 5].map((k) => parseInt(c.slice(k, k + 2), 16));
const TOOL_RGB = COLORS.map(hex);

function paint(canvas, w, h, colour) {
  canvas.width = w; canvas.height = h;
  const ctx = canvas.getContext("2d"), img = ctx.createImageData(w, h);
  for (let i = 0; i < w * h; i++) img.data.set([...colour(i), 255], 4 * i);
  ctx.putImageData(img, 0, 0);
}

function diverging(v) {
  const t = Math.max(-1, Math.min(1, v / 200)), end = t < 0 ? [33, 102, 172] : [178, 24, 43];
  return end.map((c) => 247 + (c - 247) * Math.abs(t));
}

function drawScan() {
  const { scan, slice } = state, hu = scan.slices[slice];
  paint($("#cScan"), scan.cols, scan.rows, (i) => { const g = ((hu[i] + 250) / 1500) * 255; return [g, g, g]; });
}

function drawCrop() {
  const { crop, scan } = state, box = $("#crop");
  box.hidden = !crop; $("#whole").hidden = !crop;
  if (!crop) return;
  const pc = (v, n) => `${(100 * v) / n}%`;
  Object.assign(box.style, { left: pc(crop.x, scan.cols), top: pc(crop.y, scan.rows), width: pc(crop.w, scan.cols), height: pc(crop.h, scan.rows) });
  $("#cropTag").textContent = `${(crop.w * scan.pixelMm).toFixed(0)} × ${(crop.h * scan.pixelMm).toFixed(0)} mm`;
}

function drawTools() {
  const { d, layer } = state, off = layer * d.w * d.h;
  paint($("#cTools"), d.w, d.h, (i) => {
    const t = d.tool[off + i];
    return t < 0 ? [0, 0, 0] : TOOL_RGB[t].map((c) => c * (0.45 + 0.55 * d.rate[off + i]));
  });
  $("#layerOut").textContent = `${layer + 1} of ${d.layers}`;
}

function drawError() {
  const { vol, d, err, kvp } = state, mask = vol.slices[0].mask;
  for (const [id, k] of [["#cErrS", "single"], ["#cErrD", "doppel"]])
    paint($(id), d.w, d.h, (i) => (mask[i] ? diverging(err[k][kvp][i]) : [0, 0, 0]));
}

const signed = (v) => { const r = Math.round(v); return r === 0 ? "0" : (r > 0 ? "+" : "−") + Math.abs(r).toLocaleString("en"); };

function drawStats() {
  const k = state.kvp;
  $("#stats tbody").replaceChildren(...regionStats(state.vol.slices[0], state.err).filter((r) => r.n).map((r) => {
    const tr = el("tr");
    tr.append(el("td", r.name), el("td", r.n.toLocaleString("en")), el("td", `${signed(r.single[k])} · ${r.singleAbs[k].toFixed(0)} HU`), el("td", `${signed(r.doppel[k])} · ${r.doppelAbs[k].toFixed(0)} HU`, "good"));
    return tr;
  }));
}

// The on-screen plan covers the slice in view; the worker plans the whole print.
function preview() {
  const { scan, slice, crop } = state;
  state.vol = prepare([scan.slices[slice]], scan.cols, scan.rows, scan.pixelMm, crop);
  const slab = scan.slices.length > 1 ? PREVIEW_MM : +$("#slab").value;
  state.d = dither(state.vol, layerIndex(1, slab, SETTINGS.layerMm));
  state.err = errors(state.vol.slices[0], state.d);
  state.layer = Math.min(state.layer, state.d.layers - 1);
  $("#layer").max = state.d.layers - 1; $("#layer").value = state.layer;
  drawTools(); drawError(); drawStats();
}

// A slice or region without tissue has no plan to show.
function blankPlan() {
  state.d = state.err = null;
  for (const id of ["#cTools", "#cErrS", "#cErrD"]) paint($(id), 1, 1, () => [0, 0, 0]);
  $("#stats tbody").replaceChildren(); $("#layerOut").textContent = "–"; $("#layer").max = 0;
}

let worker = null, timer = 0;
function plan() {
  clearTimeout(timer);
  worker?.terminate(); worker = null;
  state.job = null; $("#dl").disabled = true; $("#job").classList.add("busy");
  $("#verdict").className = "verdict"; $("#verdict").textContent = "Planning the print…";
  timer = setTimeout(() => {
    const { scan, crop, from, to } = state, single = scan.slices.length === 1;
    worker = new Worker("dist/worker.js", { type: "module" });
    worker.onmessage = ({ data }) => planned(data);
    worker.onerror = () => planned({ error: "The planner stopped. Try a smaller region or fewer slices." });
    worker.postMessage({ slices: scan.slices.slice(from, to + 1), cols: scan.cols, rows: scan.rows, pixelMm: scan.pixelMm, sliceMm: single ? +$("#slab").value : scan.sliceMm, crop });
  }, 250);
}

function noPlan(message) {
  state.job = null; $("#dl").disabled = true; $("#job").classList.remove("busy");
  $("#verdict").className = "verdict bad"; $("#verdict").textContent = message;
  for (const id of ["#fSize", "#fTime", "#fSwaps"]) $(id).textContent = "–";
  $("#heads").replaceChildren();
}

function planned({ info, report, blob, error, code }) {
  if (code === "too-big" && !state.crop) { suggestCrop(); return; }
  $("#job").classList.remove("busy");
  const v = $("#verdict"), bad = error ?? report.problems[0];
  if (bad) { noPlan(error ?? `This G-code failed its own check (${bad}), so it can't be downloaded.`); return; }
  $("#fSize").textContent = info.sizeMm.map((x) => x.toFixed(x < 10 ? 1 : 0)).join("×");
  const h = Math.floor(info.minutes / 60), m = Math.round(info.minutes % 60);
  $("#fTime").textContent = h ? `${h} h ${m} m` : `${m} min`;
  $("#fSwaps").textContent = info.toolChanges.toLocaleString("en");
  $("#heads").replaceChildren(...FILAMENTS.map((f, k) => {
    const li = el("li"), dot = el("i"), g = (info.filamentMm[k] * FILAMENT_AREA * f.density) / 1000;
    dot.style.background = COLORS[k];
    li.append(dot, el("b", `T${f.tool} ${f.name}`), el("span", g ? `${g.toFixed(1)} g` : "not needed"));
    return li;
  }));
  v.className = "verdict ok";
  v.textContent = `${report.moves.toLocaleString("en")} moves checked against the U1's bed, height, heat and flow limits.`;
  state.job = blob; $("#dl").disabled = false;
}

// Whole torsos don't fit the bed: start with a region in the middle.
function suggestCrop() {
  const { scan } = state, w = Math.min(Math.round(FIRST_CROP_MM / scan.pixelMm), scan.cols, scan.rows);
  state.crop = { x: (scan.cols - w) >> 1, y: (scan.rows - w) >> 1, w, h: w };
  note(`The whole slice is too big for the U1's ${BED[2] - BED[0]} mm bed, so this starts with a ${FIRST_CROP_MM} mm region. Drag on the scan to choose another.`);
  update();
}

function note(text) { $("#notes").append(el("li", text)); }
function fail(message) {
  $("#meta").className = "meta err";
  $("#meta").textContent = state.scan ? `${message} Still showing: ${state.label}.` : message;
}

function update() {
  drawCrop();
  try { preview(); plan(); }
  catch (e) { clearTimeout(timer); worker?.terminate(); worker = null; blankPlan(); noPlan(e.message); }
}

function open(scan, label) {
  const n = scan.slices.length, series = n > 1;
  Object.assign(state, { scan, label, crop: null, slice: n >> 1, from: 0, to: n - 1, layer: 0 });
  // A long series would print for days: start with 10 mm around the middle.
  if (series) {
    const half = Math.max(1, Math.round(5 / scan.sliceMm));
    state.from = Math.max(0, state.slice - half); state.to = Math.min(n - 1, state.slice + half - 1);
  }
  $("#meta").className = "meta";
  $("#meta").textContent = [label, series && `${n} slices, ${scan.sliceMm.toFixed(1)} mm apart`, `${scan.cols}×${scan.rows}`, `${scan.pixelMm.toFixed(2)} mm pixels`, isFinite(scan.kvp) && `${scan.kvp} kVp`].filter(Boolean).join(", ");
  $("#notes").replaceChildren();
  scan.notes.forEach(note);
  $("#rangeRow").hidden = !series; $("#slabRow").hidden = series; $("#slice").hidden = !series; $("#sliceTxt").hidden = !series;
  for (const id of ["#from", "#to", "#slice"]) $(id).max = n;
  syncRange(); drawScan(); update();
}

function syncRange() {
  const { from, to, slice, scan } = state;
  $("#from").value = from + 1; $("#to").value = to + 1; $("#slice").value = slice + 1;
  $("#fromOut").textContent = from + 1;
  $("#toOut").textContent = `${to + 1}, ${((to - from + 1) * scan.sliceMm).toFixed(1)} mm in all`;
  $("#sliceOut").textContent = `${slice + 1} of ${scan.slices.length}`;
  $("#slabOut").textContent = `${(+$("#slab").value).toFixed(1)} mm`;
}

let request = 0;                    // only the latest load may show; a slow one that finishes late is dropped
async function readFiles(files) {
  files = files.filter((f) => !/(^|\/)(\.|DICOMDIR)/.test(f.webkitRelativePath || f.name));
  if (!files.length) return;
  const mine = ++request;
  $("#meta").className = "meta"; $("#meta").textContent = files.length > 1 ? `Reading ${files.length} files…` : "Reading…";
  const slices = [], problems = [];
  for (const f of files) {
    try { slices.push(readDicom(await f.arrayBuffer())); } catch (e) { problems.push(e.message); }
    if (mine !== request) return;
  }
  if (!slices.length) { fail(files.length > 1 ? `None of these ${files.length} files is a CT slice this page can read. ${problems[0]}` : problems[0]); return; }
  const scan = assemble(slices);
  if (problems.length) scan.notes.push(`${problems.length} of ${files.length} files skipped: ${problems[0]}`);
  open(scan, files.length > 1 ? files[0].webkitRelativePath?.split("/")[0] || "Your scan" : files[0].name);
}

// Files inside dropped folders.
async function dropped(items) {
  const out = [];
  const walk = async (entry) => {
    if (entry.isFile) out.push(await new Promise((ok, no) => entry.file(ok, no)));
    else {
      const reader = entry.createReader();
      for (let batch; (batch = await new Promise((ok, no) => reader.readEntries(ok, no))).length;) for (const e of batch) await walk(e);
    }
  };
  for (const e of [...items].map((i) => i.webkitGetAsEntry?.()).filter(Boolean)) await walk(e);
  return out;
}

$("#sample").addEventListener("click", async () => {
  const mine = ++request;
  try {
    const r = await fetch("sample-spine.dcm");
    if (!r.ok) throw new Error();
    const scan = assemble([readDicom(await r.arrayBuffer())]);
    if (mine === request) open(scan, "Sample spine");
  } catch { if (mine === request) fail("The sample couldn't be loaded. Check your connection, or drop a scan of your own."); }
});
$("#folder").addEventListener("click", () => $("#dir").click());
for (const id of ["#file", "#dir"]) $(id).addEventListener("change", (e) => { readFiles([...e.target.files]); e.target.value = ""; });
const drop = $("#drop");
for (const t of ["dragenter", "dragover"]) addEventListener(t, (e) => { e.preventDefault(); drop.classList.add("over"); });
for (const t of ["dragleave", "drop"]) addEventListener(t, () => drop.classList.remove("over"));
addEventListener("drop", async (e) => { e.preventDefault(); const files = await dropped(e.dataTransfer.items).catch(() => null); files ? readFiles(files) : fail("This folder couldn't be read. Try Open a folder instead."); });

$("#slab").addEventListener("input", () => { if (state.scan) { syncRange(); update(); } });
$("#from").addEventListener("input", (e) => { state.from = +e.target.value - 1; state.to = Math.max(state.to, state.from); show(state.from); plan(); });
$("#to").addEventListener("input", (e) => { state.to = +e.target.value - 1; state.from = Math.min(state.from, state.to); show(state.to); plan(); });
$("#slice").addEventListener("input", (e) => show(+e.target.value - 1));
function show(slice) {
  state.slice = slice; syncRange(); drawScan();
  try { preview(); } catch { blankPlan(); }      // the scan itself still shows
}
$("#layer").addEventListener("input", (e) => { if (state.d) { state.layer = +e.target.value; drawTools(); } });
$("#whole").addEventListener("click", () => { state.crop = null; $("#notes").replaceChildren(); state.scan.notes.forEach(note); update(); });

// Drag a region on the scan.
const frame = $("#frame");
let start = null;
const at = (e) => {
  const r = frame.getBoundingClientRect(), clamp = (v, n) => Math.max(0, Math.min(n, Math.round(v * n)));
  return [clamp((e.clientX - r.left) / r.width, state.scan.cols), clamp((e.clientY - r.top) / r.height, state.scan.rows)];
};
frame.addEventListener("pointerdown", (e) => { if (state.scan && e.button === 0) { start = { at: at(e), crop: state.crop }; frame.setPointerCapture(e.pointerId); } });
frame.addEventListener("pointermove", (e) => {
  if (!start) return;
  const [x, y] = at(e), [a, b] = start.at;
  const crop = { x: Math.min(a, x), y: Math.min(b, y), w: Math.abs(x - a), h: Math.abs(y - b) };
  if (crop.w && crop.h) { state.crop = crop; drawCrop(); }
});
const finish = (cancelled) => {
  if (!start) return;
  const before = start.crop, c = state.crop, px = state.scan.pixelMm;
  start = null;
  if (cancelled || c === before) { state.crop = before; drawCrop(); return; }
  if (c.w * px < 8 || c.h * px < 8) { state.crop = before; drawCrop(); return; }       // a tap, not a region
  update();
};
frame.addEventListener("pointerup", () => finish(false));
frame.addEventListener("pointercancel", () => finish(true));

const pick = (selector, act) => document.querySelectorAll(selector).forEach((b) => b.addEventListener("click", () => {
  document.querySelectorAll(selector).forEach((x) => { x.classList.toggle("on", x === b); if (x.matches("[role=tab]")) x.setAttribute("aria-selected", x === b); });
  act(b);
}));
pick(".tab", (b) => document.querySelectorAll(".view").forEach((v) => v.classList.toggle("on", v.id === "v-" + b.dataset.view)));
pick(".chip", (b) => { state.kvp = +b.dataset.kvp; if (state.err) { drawError(); drawStats(); } });

$("#dl").addEventListener("click", () => {
  const a = el("a"), url = URL.createObjectURL(state.job);
  a.href = url; a.download = "doppel-phantom.gcode"; a.click();
  setTimeout(() => URL.revokeObjectURL(url), 10000);
});
$("#legend").append(...FILAMENTS.map((f, k) => { const li = el("li"), i = el("i"); i.style.background = COLORS[k]; li.append(i, `T${f.tool} ${f.name}`); return li; }));

const sections = ["demo", "science", "print"].map((id) => document.getElementById(id));
addEventListener("scroll", () => {
  const end = innerHeight + scrollY >= document.documentElement.scrollHeight - 2;
  const cur = end ? "print" : sections.filter((s) => s.getBoundingClientRect().top < 200).pop()?.id ?? "demo";
  document.querySelectorAll("nav a").forEach((a) => a.classList.toggle("on", a.getAttribute("href") === "#" + cur));
}, { passive: true });

$("#sample").click();
