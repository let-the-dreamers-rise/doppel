// The material solve in the browser, for calibrated filaments: a port of doppel/solve.py.
// With uncalibrated filaments it gives the table that ships in tables.json; test/calibrate.mjs checks both.
import P from "./physics.json" with { type: "json" };

const HU0 = -1000, COUNT = 3001, STEPS = 2001, SOURCE = P.kvp.indexOf(120);
const E = P.spectra[0].length, F = P.filaments.length;
const dot = (a, b) => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; };

// Attenuation curve of the tissue at every CT number, mixed from its two ICRU neighbours by mass.
function tissueCurves() {
  const T = P.tissues, src = P.spectra[SOURCE], water = P.water[SOURCE], curve = [];
  const tissue = T.map((t) => dot(t.mu, src));
  for (let j = 0; j < T.length - 1; j++) for (let k = 0; k < STEPS; k++) {
    const w = k / (STEPS - 1), a = (1 - w) / T[j].density, b = w / T[j + 1].density, d = 1 / (a + b);
    curve.push({ j, a: d * a, b: d * b, mu: d * (a * tissue[j] + b * tissue[j + 1]) });
  }
  const hu = curve.map((c) => (1000 * (c.mu - water)) / water), out = [];
  for (let i = 0, k = 0; i < COUNT; i++) {
    const h = HU0 + i, want = water * (1 + h / 1000);
    while (k < hu.length - 1 && hu[k] < h) k++;
    const c = h <= hu[0] ? curve[0] : h >= hu[hu.length - 1] ? curve[curve.length - 1] : curve[k], s = want / c.mu;
    out.push(Float64Array.from({ length: E }, (_, e) => s * (c.a * T[c.j].mu[e] + c.b * T[c.j + 1].mu[e])));
  }
  return out;
}
let curves = null;

// Least squares with x >= 0 over at most five columns, from the normal equations: the best of all supports.
function nnls(G, g, n) {
  let best = null, least = Infinity;
  for (let set = 1; set < 1 << n; set++) {
    const use = [];
    for (let i = 0; i < n; i++) if (set & (1 << i)) use.push(i);
    const m = use.length, A = use.map((i) => [...use.map((j) => G[i][j]), g[i]]);
    for (let i = 0; i < m; i++) for (let r = i + 1; r < m; r++) {        // symmetric and positive: no pivoting
      const q = A[r][i] / A[i][i];
      for (let c = i; c <= m; c++) A[r][c] -= q * A[i][c];
    }
    const x = new Array(n).fill(0);
    let ok = true, gain = 0;
    for (let i = m - 1; i >= 0; i--) {
      let v = A[i][m];
      for (let c = i + 1; c < m; c++) v -= A[i][c] * x[use[c]];
      x[use[i]] = v / A[i][i];
      if (!(x[use[i]] >= 0)) { ok = false; break; }
    }
    if (!ok) continue;
    for (const i of use) gain -= x[i] * g[i];
    if (gain < least) { least = gain; best = x; }
  }
  return best;
}

// Filament fractions for every CT number from -1000 to 2000 HU, as rows of tables.json's "fractions".
export function solve(density) {
  curves ??= tissueCurves();
  const fil = P.filaments.map((mu, k) => mu.map((v) => v * density[k]));
  const eff = P.spectra.map((w) => fil.map((mu) => dot(mu, w)));          // (voltage, filament)
  const sum = Float64Array.from({ length: E }, (_, e) => P.fit.reduce((s, k) => s + P.spectra[k][e], 0));
  const top = Math.max(...sum), weight2 = sum.map((v) => v / top);
  const single = fil.map((_, k) => P.fit.reduce((s, v) => s + eff[v][k] / P.water[v], 0));
  const pairs = [];
  for (let a = 0; a < F; a++) for (let b = a + 1; b < F; b++) pairs.push([a, b]);
  const all = fil.map((_, k) => k);

  return curves.map((target) => {
    if (Math.min(...target) <= 0) return new Array(F).fill(0);
    const goal = P.spectra.map((w) => dot(target, w));
    const worst = (x) => Math.max(...P.spectra.map((_, v) => Math.abs((1000 * (dot(eff[v], x) - goal[v])) / P.water[v])));
    let x = null, err = Infinity;
    const want = P.fit.reduce((s, v) => s + goal[v] / P.water[v], 0);
    for (let k = 0; k < F; k++) {
      const one = new Array(F).fill(0);
      one[k] = Math.min(1, want / single[k]);
      const e = worst(one);
      if (e < err) { x = one; err = e; }
    }
    if (err > P.tolerance) {
      // Gram matrix of the relative fit, shared by every choice of filaments; the last column is air.
      const G = all.map((a) => all.map((b) => { let s = 1e4 + (a === b ? 1e-6 * P.cost[a] ** 2 : 1e-6 * P.cost[a] * P.cost[b]); for (let e = 0; e < E; e++) s += (weight2[e] * fil[a][e] * fil[b][e]) / target[e] ** 2; return s; }));
      const g = all.map((a) => { let s = 1e4; for (let e = 0; e < E; e++) s += (weight2[e] * fil[a][e]) / target[e]; return s; });
      const fit = (use) => {
        const n = use.length, M = use.map((a) => [...use.map((b) => G[a][b]), 1e4]);
        M.push(new Array(n + 1).fill(1e4));
        const s = nnls(M, [...use.map((a) => g[a]), 1e4], n + 1), y = new Array(F).fill(0);
        use.forEach((a, i) => { y[a] = s[i]; });
        const total = Math.max(1, y.reduce((p, v) => p + v, 0));
        return y.map((v) => v / total);
      };
      const tries = pairs.map(fit), errs = tries.map(worst), j = errs.indexOf(Math.min(...errs));
      x = errs[j] <= P.tolerance ? tries[j] : fit(all);
    }
    return x.map((v) => Math.round(v * 1e4) / 1e4);
  });
}

// Printed density of each filament as a share of the built-in one, from [toolhead, fill, HU] readings
// at one tube voltage: the least-squares slope through air. 1 where nothing was read.
export function densities(readings, kvp) {
  const v = P.kvp.indexOf(kvp);
  if (v < 0) throw new Error(`Pick a tube voltage of ${P.kvp.join(", ")} kVp.`);
  const num = new Array(F).fill(0), den = new Array(F).fill(0);
  for (const [t, fill, hu] of readings) {
    if (!(fill > 0 && fill <= 1 && Number.isFinite(hu) && t in P.filaments)) throw new Error("A reading is not a number.");
    const expected = fill * dot(P.filaments[t], P.spectra[v]);
    num[t] += expected * P.water[v] * (1 + hu / 1000); den[t] += expected ** 2;
  }
  return num.map((n, t) => (den[t] ? Math.round((n / den[t]) * 1e4) / 1e4 : 1));
}

// CT number that a pad of this fill reads if the filament prints at this density.
export const expectedHu = (t, fill, kvp, density = 1) => { const v = P.kvp.indexOf(kvp); return 1000 * ((fill * density * dot(P.filaments[t], P.spectra[v])) / P.water[v] - 1); };
export const VOLTAGES = P.kvp, DENSITY_RANGE = [0.5, 1.5];
