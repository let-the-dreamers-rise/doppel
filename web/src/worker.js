import { coupon, dither, layerIndex, prepare, setDensity } from "./engine.js";
import { write, SETTINGS } from "./u1.js";
import { check } from "./check.js";

const MAX_CELLS = 12e6;

self.onmessage = ({ data: { slices, cols, rows, pixelMm, sliceMm, crop, density, kind } }) => {
  try {
    if (kind === "coupon") { const c = coupon(); finish(write(c, c.footprint)); return; }
    setDensity(density);
    const vol = prepare(slices, cols, rows, pixelMm, crop);
    const layers = layerIndex(slices.length, sliceMm, SETTINGS.layerMm);
    if (vol.w * vol.h * layers.length > MAX_CELLS)
      throw new Error("That's too much for a browser. Pick fewer slices or a smaller region, or use the command line.");
    finish(write(dither(vol, layers), vol.footprint));
  } catch (e) { self.postMessage({ error: e.message, code: e.code }); }
};

function finish({ chunks, info }) { self.postMessage({ info, report: check(chunks), blob: new Blob(chunks, { type: "text/plain" }) }); }
