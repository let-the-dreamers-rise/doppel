import { checkDensities, fromText, readPads, toText } from "./calibrate.js";
import { compare, toCSV } from "./compare.js";
import { assemble, readDicom, writeDicom } from "./dicom.js";
import { COUPON, FILAMENTS, dither, errors, layerIndex, predicted, prepare, regionStats, setDensity } from "./engine.js";
import { VOLTAGES, densities, expectedHu } from "./solve.js";
import { BED, FILAMENT_AREA, SETTINGS } from "./u1.js";

const $ = (s) => document.querySelector(s);
const COLORS = ["#e9e4d8", "#4c6ef5", "#f59f00", "#ff5c5c"];
const PLAN_KVP = [80, 120];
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

let recompare = null, again = 0;
// The on-screen plan covers the slice in view; the worker plans the whole print.
function preview() {
  const { scan, slice, crop } = state;
  state.vol = prepare([scan.slices[slice]], scan.cols, scan.rows, scan.pixelMm, crop);
  const slab = scan.slices.length > 1 ? PREVIEW_MM : +$("#slab").value;
  state.d = dither(state.vol, layerIndex(1, slab, SETTINGS.layerMm));
  state.err = errors(state.vol.slices[0], state.d);
  state.layer = Math.min(state.layer, state.d.layers - 1);
  $("#layer").max = state.d.layers - 1; $("#layer").value = state.layer;
  $("#saveDicom").disabled = false;
  drawTools(); drawError(); drawStats();
  clearTimeout(again);
  if (recompare) again = setTimeout(recompare, 400);       // the comparison follows the plan on screen
}

// A slice or region without tissue has no plan to show.
function blankPlan() {
  state.d = state.err = null;
  for (const id of ["#cTools", "#cErrS", "#cErrD"]) paint($(id), 1, 1, () => [0, 0, 0]);
  $("#saveDicom").disabled = true;
  $("#stats tbody").replaceChildren(); $("#layerOut").textContent = "–"; $("#layer").max = 0;
  clearTimeout(again); recompare?.();                      // a comparison never outlives its plan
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
    worker.postMessage({ slices: scan.slices.slice(from, to + 1), cols: scan.cols, rows: scan.rows, pixelMm: scan.pixelMm, sliceMm: single ? +$("#slab").value : scan.sliceMm, crop, density: used.density });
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
  const total = Math.round(info.minutes), h = Math.floor(total / 60), m = total % 60;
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

// Whole torsos don't fit the bed: start with a region in the middle, or on the most tissue if the middle is mostly air.
function suggestCrop() {
  const { scan } = state, w = Math.min(Math.round(FIRST_CROP_MM / scan.pixelMm), scan.cols, scan.rows);
  const hu = scan.slices[state.slice], step = Math.max(1, w >> 3), skip = Math.max(1, w >> 5);
  const tissue = (x, y) => { let n = 0, all = 0; for (let v = y; v < y + w; v += skip) for (let u = x; u < x + w; u += skip) { all++; n += hu[v * scan.cols + u] > -500; } return n / all; };
  let best = { x: (scan.cols - w) >> 1, y: (scan.rows - w) >> 1 }, share = tissue(best.x, best.y);
  if (share < 0.5) for (let y = 0; y <= scan.rows - w; y += step) for (let x = 0; x <= scan.cols - w; x += step) { const s = tissue(x, y); if (s > share) { share = s; best = { x, y }; } }
  state.crop = { ...best, w, h: w };
  note(`The whole slice is too big for the U1's ${BED[2] - BED[0]} mm bed, so this starts with a ${FIRST_CROP_MM} mm region. Choose another on the scan if you like.`);
  update();
}

function note(text) { $("#notes").append(el("li", text)); }
function fail(message) {
  $("#meta").className = "meta err";
  $("#meta").textContent = state.scan ? `${message} Still showing: ${state.label}.` : message;
}

function update() {
  drawCrop();
  try { preview(); }
  catch (e) { if (state.scan.slices.length < 2) { noTissue(e); return; } blankPlan(); }      // other slices of the range may hold tissue
  try { plan(); } catch (e) { noTissue(e); }
}
function noTissue(e) { clearTimeout(timer); worker?.terminate(); worker = null; blankPlan(); noPlan(e.message); }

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

// Read files into one scan. Throws when no file is a CT slice.
async function readScan(files, stale = () => false) {
  const slices = [], problems = [];
  for (const f of files) {
    try { slices.push(readDicom(await f.arrayBuffer())); } catch (e) { problems.push(e.message); }
    if (stale()) return null;
  }
  if (!slices.length) throw new Error(files.length > 1 ? `None of these ${files.length} files is a CT slice this page can read. ${problems[0]}` : problems[0]);
  const scan = assemble(slices);
  if (problems.length) scan.notes.push(`${problems.length} of ${files.length} files skipped: ${problems[0]}`);
  return scan;
}
const usable = (files) => files.filter((f) => !/(^|\/)(\.|DICOMDIR)/.test(f.webkitRelativePath || f.name));

let request = 0;                    // only the latest load may show; a slow one that finishes late is dropped
async function readFiles(files) {
  files = usable(files);
  if (!files.length) return;
  const mine = ++request;
  $("#meta").className = "meta"; $("#meta").textContent = files.length > 1 ? `Reading ${files.length} files…` : "Reading…";
  try {
    const scan = await readScan(files, () => mine !== request);
    if (scan) open(scan, files.length > 1 ? files[0].webkitRelativePath?.split("/")[0] || "Your scan" : files[0].name);
  } catch (e) { if (mine === request) fail(e.message); }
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
addEventListener("drop", async (e) => {
  e.preventDefault();
  const box = e.target.closest?.("#calibrate, #compare")?.querySelector(".drop input");
  if (box) { box.files = e.dataTransfer.files; box.dispatchEvent(new Event("change")); return; }      // that section's own scan
  const files = await dropped(e.dataTransfer.items).catch(() => null); files ? readFiles(files) : fail("This folder couldn't be read. Try Open a folder instead.");
});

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
// A finger scrolls the page over the scan until "Choose a region" is pressed; a mouse drags right away.
const choosing = (on) => { frame.classList.toggle("choosing", on); $("#choose").textContent = on ? "Drag on the scan now, or press here to stop" : "Choose a region"; };
$("#choose").addEventListener("click", () => { choosing(!frame.classList.contains("choosing")); if (frame.classList.contains("choosing")) { $(".tab[data-view=scan]").click(); frame.scrollIntoView({ block: "center", behavior: "smooth" }); } });
const at = (e) => {
  const r = frame.getBoundingClientRect(), clamp = (v, n) => Math.max(0, Math.min(n, Math.round(v * n)));
  return [clamp((e.clientX - r.left) / r.width, state.scan.cols), clamp((e.clientY - r.top) / r.height, state.scan.rows)];
};
frame.addEventListener("pointerdown", (e) => { if (state.scan && e.button === 0 && (e.pointerType !== "touch" || frame.classList.contains("choosing"))) { start = { at: at(e), crop: state.crop }; frame.setPointerCapture(e.pointerId); } });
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
  choosing(false); update();
};
frame.addEventListener("pointerup", () => finish(false));
frame.addEventListener("pointercancel", () => finish(true));

const pick = (selector, act) => document.querySelectorAll(selector).forEach((b) => b.addEventListener("click", () => {
  document.querySelectorAll(selector).forEach((x) => { x.classList.toggle("on", x === b); if (x.matches("[role=tab]")) x.setAttribute("aria-selected", x === b); });
  act(b);
}));
document.querySelector(".tabs").addEventListener("keydown", (e) => {
  const tabs = [...document.querySelectorAll(".tab")], step = { ArrowRight: 1, ArrowLeft: -1 }[e.key], i = tabs.indexOf(document.activeElement);
  if (step && i >= 0) { const next = tabs[(i + step + tabs.length) % tabs.length]; next.focus(); next.click(); }
});
pick(".tab", (b) => document.querySelectorAll(".view").forEach((v) => v.classList.toggle("on", v.id === "v-" + b.dataset.view)));
pick(".chip", (b) => { state.kvp = +b.dataset.kvp; if (state.err) { drawError(); drawStats(); } });

function save(blob, name) {
  const a = el("a"), url = URL.createObjectURL(blob);
  a.href = url; a.download = name; a.click();
  setTimeout(() => URL.revokeObjectURL(url), 10000);
}
$("#dl").addEventListener("click", () => save(state.job, "doppel-phantom.gcode"));
$("#saveDicom").addEventListener("click", () => {
  const { d, kvp, scan } = state, volts = PLAN_KVP[kvp];
  save(writeDicom({ hu: predicted(d, kvp), w: d.w, h: d.h, pixelMm: d.cell, sliceMm: scan.slices.length > 1 ? PREVIEW_MM : +$("#slab").value, kvp: volts, description: `DOPPEL predicted scan ${volts} kVp` }), `doppel-predicted-${volts}kvp.dcm`);
});
$("#legend").append(...FILAMENTS.map((f, k) => { const li = el("li"), i = el("i"); i.style.background = COLORS[k]; li.append(i, `T${f.tool} ${f.name}`); return li; }));

// --- calibration: readings of the coupon, what they imply, and which one is in use ---
const cal = { scan: null, slice: 0, taps: [], table: FILAMENTS.map(() => COUPON.fills.map(() => null)), kvp: 120 };
const used = { density: null, file: null };
const STORE = "doppel-calibration";
const TAPS = ["T0 at 100% fill", "T3 at 100% fill", "T0 at 30% fill"];

const readings = () => cal.table.flatMap((row, t) => row.map((hu, j) => [t, COUPON.fills[j], hu])).filter((r) => r[2] !== null);

function drawPads() {
  $("#padTable tbody").replaceChildren(...FILAMENTS.map((f, t) => {
    const tr = el("tr");
    tr.append(el("td", `T${f.tool} ${f.name}`), ...COUPON.fills.map((fill, j) => {
      const td = el("td"), input = el("input"), hu = cal.table[t][j];
      Object.assign(input, { type: "text", inputMode: "text", placeholder: expectedHu(t, fill, cal.kvp).toFixed(0), value: hu === null ? "" : Math.round(hu) });
      input.setAttribute("aria-label", `T${f.tool} ${f.name} at ${100 * fill}% fill, HU`);
      input.addEventListener("input", () => {
        const text = input.value.trim().replace("−", "-").replace(/\s*HU$/i, "").replace(/^([+-]?\d{1,3})((?:,\d{3})+)$/, (m) => m.replaceAll(",", "")).replace(",", "."), v = text === "" ? null : Number(text), ok = v === null || (Number.isFinite(v) && v >= -1100 && v <= 20000);
        input.classList.toggle("bad", !ok);
        input.setAttribute("aria-invalid", !ok);
        cal.table[t][j] = ok ? v : null;
        judge();
      });
      td.append(input);
      return td;
    }), el("td", "–", "density"));
    return tr;
  }));
  judge();
}

// Show what the readings mean; the button is on only while they make sense.
function judge() {
  const list = readings(), v = $("#calVerdict"), cells = document.querySelectorAll("#padTable .density");
  cells.forEach((c) => { c.textContent = "–"; });
  for (const id of ["#calUse", "#calSave"]) $(id).disabled = true;
  if (document.querySelector("#padTable input.bad")) { v.className = "verdict bad"; v.textContent = "The reading in red isn't a number between −1,100 and 20,000 HU."; return; }
  if (!list.length) { v.className = "verdict"; v.textContent = used.density ? "A calibration is in use." : "No readings yet."; return; }
  const d = densities(list, cal.kvp);
  d.forEach((x, t) => { if (list.some((r) => r[0] === t)) cells[t].textContent = `${(100 * x).toFixed(1)}%`; });
  try { checkDensities(d); } catch (e) { v.className = "verdict bad"; v.textContent = e.message; return; }
  const off = Math.max(...list.map(([t, fill, hu]) => Math.abs(hu - expectedHu(t, fill, cal.kvp, d[t]))));
  v.className = "verdict ok"; v.textContent = `The readings fit within ${off.toFixed(0)} HU.${off > 40 ? " That is a lot: check the taps, or whether a nozzle clogged." : ""}${used.file && JSON.stringify([used.file.kvp, used.file.readings]) !== JSON.stringify([cal.kvp, list]) ? " These aren't the numbers in use yet." : ""}`;
  for (const id of ["#calUse", "#calSave"]) $(id).disabled = false;
}

function useCalibration(c) {
  used.file = c; used.density = c && densities(c.readings, c.kvp);
  setDensity(used.density);
  try { c ? localStorage.setItem(STORE, toText(c)) : localStorage.removeItem(STORE); } catch { /* private mode: it lasts until the page closes */ }
  $("#using").textContent = c ? `Using your calibration: ${FILAMENTS.map((f, t) => (c.readings.some((r) => r[0] === t) ? `T${f.tool} ${(100 * used.density[t]).toFixed(0)}%` : null)).filter(Boolean).join(", ")} of the built-in density.` : "";
  $("#calClear").disabled = !c;
  if (state.scan) update();
}

function showCalibration({ kvp, readings: list }) {
  cal.kvp = kvp; $("#calKvp").value = kvp;
  cal.table = FILAMENTS.map((_, t) => COUPON.fills.map((fill) => list.find((r) => r[0] === t && Math.abs(r[1] - fill) < 1e-6)?.[2] ?? null));
  drawPads();
}

function drawCoupon() {
  const { scan, slice, taps } = cal, hu = scan.slices[slice], ns = "http://www.w3.org/2000/svg";
  paint($("#cCoupon"), scan.cols, scan.rows, (i) => { const g = ((hu[i] + 1000) / 2200) * 255; return [g, g, g]; });
  const svg = $("#pads"); svg.setAttribute("viewBox", `0 0 ${scan.cols} ${scan.rows}`);
  const ring = ([x, y, r]) => { const c = document.createElementNS(ns, "circle"); c.setAttribute("cx", x); c.setAttribute("cy", y); c.setAttribute("r", r); return c; };
  svg.replaceChildren(...taps.map(([x, y]) => ring([x, y, 1.5 / scan.pixelMm])));
  $("#tapNote").textContent = taps.length < 3 ? `Tap the middle of ${TAPS[taps.length]} (${taps.length + 1} of 3).` : "All twelve pads are read. Check that each ring sits inside its pad.";
  if (taps.length < 3) return;
  try {
    const pads = readPads({ hu, w: scan.cols, h: scan.rows, pixelMm: scan.pixelMm }, taps);
    svg.replaceChildren(...pads.map((p) => ring([p.x, p.y, p.r])));
    for (const p of pads) cal.table[p.t][COUPON.fills.indexOf(p.fill)] = p.clipped ? null : p.hu;
    if (pads.some((p) => p.clipped)) $("#tapNote").textContent += " Pads brighter than this scanner can show are left out.";
    drawPads();
  } catch (e) { cal.taps = []; svg.replaceChildren(); $("#tapNote").textContent = `${e.message} Tap the middle of ${TAPS[0]} to start again.`; }
}

$("#calKvp").append(...VOLTAGES.map((v) => { const o = el("option", `${v} kVp`); o.value = v; o.selected = v === cal.kvp; return o; }));
$("#calKvp").addEventListener("change", (e) => { cal.kvp = +e.target.value; drawPads(); });
$("#couponDl").addEventListener("click", (e) => {
  const button = e.currentTarget, w = new Worker("dist/worker.js", { type: "module" });
  button.disabled = true;
  const end = (message) => { button.disabled = false; w.terminate(); $("#couponMeta").className = "meta" + (message ? " err" : ""); $("#couponMeta").textContent = message ?? ""; };
  w.onmessage = ({ data }) => { const bad = data.error ?? data.report.problems[0]; if (!bad) save(data.blob, "doppel-coupon.gcode"); end(bad); };
  w.onerror = () => end("The coupon couldn't be made. Reload the page and try again.");
  w.postMessage({ kind: "coupon" });
});
let couponRequest = 0, rescanRequest = 0;      // the file chosen last wins, however long the others take
$("#couponFile").addEventListener("change", async (e) => {
  const files = usable([...e.target.files]), meta = $("#couponMeta"); e.target.value = "";
  if (!files.length) return;
  const mine = ++couponRequest;
  meta.className = "meta"; meta.textContent = "Reading…";
  try {
    const scan = await readScan(files, () => mine !== couponRequest);
    if (mine !== couponRequest) return;
    Object.assign(cal, { scan, slice: scan.slices.length >> 1, taps: [], table: FILAMENTS.map(() => COUPON.fills.map(() => null)) });
    const near = VOLTAGES.find((v) => Math.abs(v - scan.kvp) <= 2);
    if (near) { cal.kvp = near; $("#calKvp").value = near; }
    drawPads();
    meta.textContent = `${files.length > 1 ? `${scan.slices.length} slices` : files[0].name}, ${isFinite(scan.kvp) ? `${scan.kvp} kVp` : "no tube voltage in the file"}.${near ? "" : " Pick the tube voltage below."}`;
    $("#couponView").hidden = false; $("#couponSlice").hidden = scan.slices.length < 2; $("#couponSlice").max = scan.slices.length; $("#couponSlice").value = cal.slice + 1;
    drawCoupon();
  } catch (err) { if (mine !== couponRequest) return; meta.className = "meta err"; meta.textContent = err.message; }
});
$("#couponSlice").addEventListener("input", (e) => { cal.slice = +e.target.value - 1; drawCoupon(); });
$("#tapAgain").addEventListener("click", () => { cal.taps = []; drawCoupon(); });
$("#couponFrame").addEventListener("click", (e) => {
  if (!cal.scan || cal.taps.length > 2) return;
  const r = e.currentTarget.getBoundingClientRect();
  cal.taps.push([((e.clientX - r.left) / r.width) * cal.scan.cols, ((e.clientY - r.top) / r.height) * cal.scan.rows]);
  drawCoupon();
});
$("#calUse").addEventListener("click", () => { useCalibration({ kvp: cal.kvp, readings: readings() }); $("#calVerdict").textContent = "In use. Every print and every error map now takes your filaments' numbers."; });
$("#calSave").addEventListener("click", () => save(new Blob([toText({ kvp: cal.kvp, readings: readings() })], { type: "application/json" }), "doppel-calibration.json"));
$("#calOpen").addEventListener("click", () => $("#calFile").click());
$("#calFile").addEventListener("change", async (e) => {
  const f = e.target.files[0]; e.target.value = "";
  if (!f) return;
  try { const c = fromText(await f.text()); showCalibration(c); useCalibration(c); $("#calVerdict").textContent = `${f.name} is in use.`; }
  catch (err) { $("#calVerdict").className = "verdict bad"; $("#calVerdict").textContent = err.message; }
});
$("#calClear").addEventListener("click", () => { useCalibration(null); cal.table = FILAMENTS.map(() => COUPON.fills.map(() => null)); cal.taps = []; if (cal.scan) drawCoupon(); drawPads(); });

drawPads();
try { const text = localStorage.getItem(STORE); if (text) { const c = fromText(text); showCalibration(c); useCalibration(c); } } catch { /* nothing stored that still reads */ }

// --- comparing a scan of the print ---
let result = null;
function showRescan(scan, label) {
  const meta = $("#rescanMeta");
  try {
    if (!state.d) throw new Error("Open the patient's scan under Try it first.");
    const voltage = Math.abs(scan.kvp - 80) < Math.abs(scan.kvp - 120) ? 0 : 1, exact = Math.abs(scan.kvp - PLAN_KVP[voltage]) <= 2, plan = state.vol.slices[0];
    const r = compare(plan, scan, voltage), g = (v) => { const k = Number.isNaN(v) ? 0 : ((v + 250) / 1500) * 255; return [k, k, k]; };
    result = { stats: r.stats, kvp: PLAN_KVP[voltage] };
    $("#rescanView").hidden = false;
    paint($("#cWant"), plan.w, plan.h, (i) => (plan.mask[i] ? g(r.want[i]) : [0, 0, 0]));
    paint($("#cGot"), plan.w, plan.h, (i) => g(r.got[i]));
    paint($("#cDiff"), plan.w, plan.h, (i) => (Number.isNaN(r.diff[i]) ? [0, 0, 0] : diverging(r.diff[i])));
    $("#rescanStats tbody").replaceChildren(...r.stats.map((s) => { const tr = el("tr"); tr.append(el("td", s.name), el("td", s.n.toLocaleString("en")), el("td", `${signed(s.bias)} HU`), el("td", `${s.abs.toFixed(0)} HU`), el("td", `${Math.round(100 * s.near)}%`)); return tr; }));
    const turn = Math.round((r.pose.angle * 180) / Math.PI);
    meta.className = "meta";
    meta.textContent = `${label}. ${scan.slices.length > 1 ? `Slice ${r.slice + 1} of ${scan.slices.length} fits best. ` : ""}The print lies ${turn ? `turned by ${turn}°` : "straight"}${r.pose.flip < 0 ? " and mirrored" : ""}. Compared at ${PLAN_KVP[voltage]} kVp${exact ? "" : `, though the file says ${isFinite(scan.kvp) ? `${scan.kvp} kVp` : "nothing about its voltage"}`}.`;
  } catch (e) {
    result = null; $("#rescanView").hidden = true; $("#rescanStats tbody").replaceChildren();
    meta.className = "meta err"; meta.textContent = e.message;
  }
  $("#rescanCsv").disabled = !result;
}
$("#rescanFile").addEventListener("change", async (e) => {
  const files = usable([...e.target.files]); e.target.value = "";
  if (!files.length) return;
  const mine = ++rescanRequest;
  $("#rescanMeta").className = "meta"; $("#rescanMeta").textContent = "Reading and lining up…";
  try { const scan = await readScan(files, () => mine !== rescanRequest); await new Promise((ok) => setTimeout(ok, 30)); if (mine !== rescanRequest) return; recompare = () => showRescan(scan, files.length > 1 ? `${files.length} files` : files[0].name); recompare(); }
  catch (err) { if (mine !== rescanRequest) return; recompare = () => { result = null; $("#rescanView").hidden = true; $("#rescanStats tbody").replaceChildren(); $("#rescanCsv").disabled = true; $("#rescanMeta").className = "meta err"; $("#rescanMeta").textContent = err.message; }; recompare(); }
});
$("#rescanTry").addEventListener("click", () => {
  rescanRequest++;
  recompare = () => {
    const { d } = state;
    showRescan({ slices: d ? [predicted(d, 1)] : [], cols: d?.w, rows: d?.h, pixelMm: d?.cell, kvp: 120 }, "The scan that DOPPEL predicts for this slice, not a real one");
  };
  recompare();
});
$("#rescanCsv").addEventListener("click", () => save(new Blob([toCSV(result.stats, result.kvp)], { type: "text/csv" }), "doppel-comparison.csv"));

const sections = ["demo", "calibrate", "compare", "science", "print"].map((id) => document.getElementById(id));
addEventListener("scroll", () => {
  const end = innerHeight + scrollY >= document.documentElement.scrollHeight - 2;
  const cur = end ? "print" : sections.filter((s) => s.getBoundingClientRect().top < 200).pop()?.id ?? "demo";
  document.querySelectorAll("nav a").forEach((a) => {
    const on = a.getAttribute("href") === "#" + cur, nav = a.parentElement;
    if (on && !a.classList.contains("on")) nav.scrollTo({ left: a.offsetLeft - nav.offsetLeft - 20, behavior: "smooth" });
    a.classList.toggle("on", on); on ? a.setAttribute("aria-current", "true") : a.removeAttribute("aria-current");
  });
}, { passive: true });

$("#sample").click();

// The picture at the top sweeps by itself until the visitor takes the slider.
const wipeAt = $("#wipeAt");
const wipe = () => $("#wipe").style.setProperty("--cut", `${wipeAt.value}%`);
let sweeping = !matchMedia("(prefers-reduced-motion: reduce)").matches;
for (const type of ["pointerdown", "keydown", "input"]) wipeAt.addEventListener(type, () => { sweeping = false; wipe(); });
requestAnimationFrame(function sweep(t) {
  if (!sweeping) return;
  wipeAt.value = 47 + 25 * Math.cos(t / 1430); wipe();
  requestAnimationFrame(sweep);
});
