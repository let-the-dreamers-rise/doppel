// DICOM reader for uncompressed CT slices (explicit or implicit VR, little endian).
const LONG_VR = new Set(["OB", "OD", "OF", "OL", "OV", "OW", "SQ", "SV", "UC", "UN", "UR", "UT", "UV"]);
const IMPLICIT = "1.2.840.10008.1.2", EXPLICIT = "1.2.840.10008.1.2.1", BIG = "1.2.840.10008.1.2.2";
const PIXELS = 0x7fe00010, ITEM = 0xfffee000, ITEM_END = 0xfffee00d, SEQ_END = 0xfffee0dd, OPEN = 0xffffffff;

class Reader {
  constructor(buffer) { this.v = new DataView(buffer); this.b = new Uint8Array(buffer); this.off = 0; }

  text(o, n) { return new TextDecoder("latin1").decode(this.b.subarray(o, o + n)).replace(/\0/g, "").trim(); }

  vrAt(o) { return String.fromCharCode(this.b[o], this.b[o + 1]); }

  header(explicit) {
    const { v, off } = this;
    if (off + 8 > this.b.length) return null;
    const tag = ((v.getUint16(off, true) << 16) | v.getUint16(off + 2, true)) >>> 0;
    const group = tag >>> 16;
    const vr = this.vrAt(off + 4);
    if (group !== 0xfffe && (group === 2 || explicit) && /^[A-Z]{2}$/.test(vr)) {
      const long = LONG_VR.has(vr);
      this.off = off + (long ? 12 : 8);
      return { tag, vr, len: long ? v.getUint32(off + 8, true) : v.getUint16(off + 6, true) };
    }
    this.off = off + 8;
    return { tag, vr: null, len: v.getUint32(off + 4, true) };
  }

  // Step over a sequence of undefined length, items and nested sequences included.
  skipSequence(explicit) {
    for (;;) {
      const item = this.header(explicit);
      if (!item || item.tag === SEQ_END) return;
      if (item.tag !== ITEM) throw new Error("This DICOM file is damaged (a sequence has no end).");
      if (item.len !== OPEN) { this.off += item.len; continue; }
      for (;;) {
        const e = this.header(explicit);
        if (!e || e.tag === ITEM_END) break;
        if (e.len === OPEN) this.skipSequence(e.vr === "UN" ? false : explicit);
        else this.off += e.len;
      }
    }
  }
}

export function readDicom(buffer) {
  try { return parse(buffer); }
  catch (e) { throw e instanceof RangeError ? new Error("This DICOM file is damaged.") : e; }
}

function parse(buffer) {
  const r = new Reader(buffer);
  if (r.b.length < 140) throw new Error("This isn't a DICOM file.");
  const magic = r.text(128, 4) === "DICM";
  if (magic) r.off = 132;
  else if (r.v.getUint16(0, true) > 8) throw new Error("This isn't a DICOM file.");
  let explicit = /^[A-Z]{2}$/.test(r.vrAt(r.off + 4)), syntax = null, dataset = false;
  const tags = new Map();
  let pixels = null;
  for (let e; (e = r.header(dataset ? explicit : true));) {
    if (!dataset && e.tag >>> 16 !== 2) {          // first element after the file header
      dataset = true;
      if (syntax === BIG) throw new Error("Big-endian DICOM isn't supported. Save it as Explicit VR Little Endian.");
      if (syntax && syntax !== IMPLICIT && syntax !== EXPLICIT)
        throw new Error("This scan is compressed. Decompress it first, for example with: gdcmconv --raw in.dcm out.dcm");
      explicit = syntax ? syntax === EXPLICIT : e.vr !== null;
    }
    if (e.tag === PIXELS) { pixels = { off: r.off, len: e.len }; break; }
    if (e.len === OPEN) { r.skipSequence(e.vr === "UN" ? false : explicit); continue; }
    if (e.tag === 0x00020010) syntax = r.text(r.off, e.len);
    tags.set(e.tag, { off: r.off, len: e.len });
    r.off += e.len;
  }
  const u16 = (t, d) => { const e = tags.get(t); return e && e.len >= 2 ? r.v.getUint16(e.off, true) : d; };
  const str = (t) => { const e = tags.get(t); return e ? r.text(e.off, e.len) : ""; };
  const nums = (t) => str(t).split("\\").map(parseFloat).filter(Number.isFinite);
  const num = (t, d) => nums(t)[0] ?? d;

  const modality = str(0x00080060);
  if (modality && modality !== "CT") throw new Error(`${/^[A-Z]{2,8}$/.test(modality) ? `This file is marked ${modality}, not CT` : "This file isn't marked as CT"}. DOPPEL needs a CT scan.`);
  if (!pixels) throw new Error(magic ? "This DICOM file holds no image." : "This isn't a DICOM file.");
  if (pixels.len === OPEN) throw new Error("This scan is compressed. Decompress it first, for example with: gdcmconv --raw in.dcm out.dcm");
  if (num(0x00280008, 1) > 1) throw new Error("Multi-frame DICOM isn't supported yet. Export one file per slice.");
  const rows = u16(0x00280010), cols = u16(0x00280011), n = rows * cols;
  if (u16(0x00280100, 16) !== 16 || u16(0x00280002, 1) !== 1) throw new Error("Only 16-bit greyscale CT slices are supported.");
  if (!n || pixels.off + 2 * n > r.b.length) throw new Error("This file is cut short: part of the image is missing.");
  const spacing = nums(0x00280030);
  if (spacing.length < 2 || !(spacing[0] > 0 && spacing[1] > 0)) throw new Error("This file has no pixel size, so it can't be printed to scale.");
  if (Math.abs(spacing[0] - spacing[1]) > 0.01 * spacing[0]) throw new Error("Scans with non-square pixels aren't supported.");

  const stored = u16(0x00280101, 16), signed = u16(0x00280103, 0) === 1;
  const slope = num(0x00281053, 1), intercept = num(0x00281052, 0);
  const mask = stored < 16 ? (1 << stored) - 1 : 0xffff, half = 1 << (stored - 1);
  const hu = new Float32Array(n);
  for (let i = 0; i < n; i++) {
    let raw = r.v.getUint16(pixels.off + 2 * i, true) & mask;
    if (signed && raw >= half) raw -= 2 * half;
    hu[i] = raw * slope + intercept;
  }
  const pos = nums(0x00200032), o = nums(0x00200037);
  const [a, b, c, d, e, f] = o.length === 6 ? o : [1, 0, 0, 0, 1, 0];
  const z = pos.length === 3 ? pos[0] * (b * f - c * e) + pos[1] * (c * d - a * f) + pos[2] * (a * e - b * d) : null;
  return { rows, cols, hu, pixelMm: spacing[0], sliceMm: Math.abs(num(0x00180050, 0)) || 1, kvp: num(0x00180060, 0) || NaN, z, instance: num(0x00200013, null), series: str(0x0020000e) };
}

// Turn loose slices into one scan: the largest series, sorted along its axis, one per position.
export function assemble(slices) {
  const groups = new Map();
  for (const s of slices) {
    const key = `${s.series}|${s.rows}|${s.cols}`;
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key).push(s);
  }
  const best = [...groups.values()].reduce((a, b) => (b.length > a.length ? b : a));
  const notes = [];
  if (groups.size > 1) notes.push(`${groups.size} series found, using the largest.`);
  let sliceMm = best[0].sliceMm, placed = best;
  if (best.some((s) => s.z === null)) {              // fall back to the order in the series
    placed = best.map((s, k) => ({ ...s, z: (s.instance ?? k) * sliceMm }));
    if (best.length > 1) notes.push(`These slices don't say where they lie, so they are taken as ${sliceMm.toFixed(1)} mm apart.`);
  }
  const byPosition = new Map();
  for (const s of placed) byPosition.set(s.z.toFixed(3), s);
  const list = [...byPosition.values()].sort((a, b) => a.z - b.z);
  if (list.length < best.length) notes.push(`${best.length - list.length} slices share a position with another and are left out.`);
  if (list.length > 1) {
    const gaps = list.slice(1).map((s, i) => s.z - list[i].z).sort((a, b) => a - b);
    const m = gaps.length >> 1;
    sliceMm = gaps.length % 2 ? gaps[m] : (gaps[m - 1] + gaps[m]) / 2;
    if (gaps[gaps.length - 1] > 1.5 * sliceMm) notes.push(`Slices are missing: one gap is ${gaps[gaps.length - 1].toFixed(1)} mm, the usual one ${sliceMm.toFixed(1)} mm.`);
  }
  const { rows, cols, pixelMm, kvp } = list[0];
  if (Math.abs(kvp - 120) > 1) notes.push(`This scan was taken at ${kvp} kVp. The material model assumes 120 kVp, so bone numbers will be off.`);
  return { rows, cols, pixelMm, sliceMm, kvp, notes, slices: list.map((s) => s.hu) };
}

// A UID under the 2.25 root, from 16 random bytes.
const uid = () => "2.25." + crypto.getRandomValues(new Uint8Array(16)).reduce((n, b) => (n << 8n) | BigInt(b), 0n);

// One CT slice as an uncompressed DICOM file (Explicit VR Little Endian). It carries no patient data.
export function writeDicom({ hu, w, h, pixelMm, sliceMm, kvp, description }) {
  const parts = [], u16 = (...v) => new Uint8Array(new Uint16Array(v).buffer), study = uid(), instance = uid();
  const text = (s, pad) => new TextEncoder().encode(s.length % 2 ? s + pad : s);
  const put = (list, tag, vr, data) => {
    const bytes = typeof data === "string" ? text(data, vr === "UI" ? "\0" : " ") : data, long = LONG_VR.has(vr), head = new DataView(new ArrayBuffer(long ? 12 : 8));
    head.setUint16(0, tag >>> 16, true); head.setUint16(2, tag & 0xffff, true); head.setUint8(4, vr.charCodeAt(0)); head.setUint8(5, vr.charCodeAt(1));
    if (long) head.setUint32(8, bytes.length, true); else head.setUint16(6, bytes.length, true);
    list.push(new Uint8Array(head.buffer), bytes);
  };
  const CT = "1.2.840.10008.5.1.4.1.1.2", ds = (v) => String(+v.toFixed(6)), meta = [];
  put(meta, 0x00020001, "OB", new Uint8Array([0, 1])); put(meta, 0x00020002, "UI", CT); put(meta, 0x00020003, "UI", instance);
  put(meta, 0x00020010, "UI", EXPLICIT); put(meta, 0x00020012, "UI", "2.25.329800735698586629295641978511506172917");
  const length = [];
  put(length, 0x00020000, "UL", new Uint8Array(new Uint32Array([meta.reduce((s, b) => s + b.length, 0)]).buffer));
  const px = Int16Array.from(hu, (v) => Math.max(-1024, Math.min(32767, Math.round(v))));
  for (const [tag, vr, data] of [
    [0x00080008, "CS", "DERIVED\\SECONDARY\\AXIAL"], [0x00080016, "UI", CT], [0x00080018, "UI", instance], [0x00080060, "CS", "CT"], [0x00080070, "LO", "DOPPEL"],
    [0x0008103e, "LO", description], [0x00100010, "PN", "DOPPEL^SIMULATED"], [0x00100020, "LO", "SIMULATED"], [0x00180050, "DS", ds(sliceMm)], [0x00180060, "DS", String(kvp)],
    [0x0020000d, "UI", study], [0x0020000e, "UI", uid()], [0x00200011, "IS", "1"], [0x00200013, "IS", "1"], [0x00200032, "DS", "0\\0\\0"], [0x00200037, "DS", "1\\0\\0\\0\\1\\0"], [0x00200052, "UI", uid()],
    [0x00280002, "US", u16(1)], [0x00280004, "CS", "MONOCHROME2"], [0x00280010, "US", u16(h)], [0x00280011, "US", u16(w)], [0x00280030, "DS", `${ds(pixelMm)}\\${ds(pixelMm)}`],
    [0x00280100, "US", u16(16)], [0x00280101, "US", u16(16)], [0x00280102, "US", u16(15)], [0x00280103, "US", u16(1)],
    [0x00281050, "DS", "500"], [0x00281051, "DS", "1500"], [0x00281052, "DS", "0"], [0x00281053, "DS", "1"], [0x00281054, "LO", "HU"], [PIXELS, "OW", new Uint8Array(px.buffer)],
  ]) put(parts, tag, vr, data);
  return new Blob([new Uint8Array(128), "DICM", ...length, ...meta, ...parts], { type: "application/dicom" });
}
