"""Per-voxel material solve: CT number -> filament volume fractions that match two spectra."""
from itertools import combinations

import numpy as np
from scipy.optimize import nnls

from .materials import FILAMENTS, STONE, TISSUES, WATER, Material
from .physics import ENERGIES_KEV, effective_mu, mu, spectrum

HU_GRID = np.arange(-1000, 2001)
SPECTRA_KVP = (80, 120)
# A bismuth fill can match 80 and 120 kVp and still miss 100 kVp by 140 HU, because its K-edge
# (90.5 keV) sits between them. So a sparse mix has to hold at these voltages as well.
CHECK_KVP = (80, 100, 120, 140)
SOURCE_KVP = 120  # the patient scan is assumed to be a single-energy 120 kVp CT


def _mu_eff(material, kvps):
    return np.array([effective_mu(mu(material.composition, material.density), spectrum(k))
                     for k in kvps])


def hu(mu_eff, mu_water):
    return 1000.0 * (mu_eff - mu_water) / mu_water


class Solver:
    """Builds lookup tables over HU_GRID once; maps a HU image to filament fractions."""

    def __init__(self, filaments=FILAMENTS, kvps=SPECTRA_KVP, high_z_cost=(0, 0, 1, 4),
                 tolerance_hu=20.0, density=1.0):
        """density: each filament's printed density as a share of the built-in one (see calibrate.py).

        tolerance_hu: use the fewest filaments whose CT number stays this close to the target
        at 80, 100, 120 and 140 kVp. Fewer filaments per voxel mean less dither texture and fewer
        tool changes. 0 always uses the full mix."""
        self.tolerance_hu = tolerance_hu
        self.filaments = list(filaments)
        self.kvps = kvps
        water = Material("water", WATER, 1.0)
        self.mu_water = _mu_eff(water, kvps)
        self.src = kvps.index(SOURCE_KVP)
        density = np.broadcast_to(np.asarray(density, float), len(self.filaments))
        self.fil_mu = np.array([_mu_eff(f, kvps) for f in self.filaments]).T * density  # (spectra, filaments)
        self.fil_mu_e = np.array([mu(f.composition, f.density) for f in self.filaments]) * density[:, None]  # (filaments, E)
        self.cost = np.array(high_z_cost, dtype=float)
        self.target_mu = self._tissue_table()
        w_check = np.array([spectrum(k) for k in CHECK_KVP])
        self.check_water = _mu_eff(water, CHECK_KVP)
        self.check_target = self.target_mu_e @ w_check.T
        self.check_fil = w_check @ self.fil_mu_e.T
        w = np.sqrt(np.array([spectrum(k) for k in kvps]).sum(axis=0))
        self.fit_w = w / w.max()
        self.fractions, self.residual = self._fraction_table()

    def _tissue_table(self):
        """Target attenuation for every source CT number: stoichiometric interpolation between
        neighbouring ICRU tissues by mass weight, density scaled outside their span.
        Sets self.target_mu_e (HU, energies) and returns spectrum-weighted values (HU, spectra)."""
        w_spec = np.array([spectrum(k) for k in self.kvps])  # (spectra, energies)
        mu_e = np.array([mu(t.composition, t.density) for t in TISSUES])  # (tissues, energies)
        rho = np.array([t.density for t in TISSUES])
        src_w = spectrum(SOURCE_KVP)
        water_src = self.mu_water[self.src]
        weights = np.linspace(0.0, 1.0, 2001)
        # Dense curve of mixtures along the tissue chain, ordered by source CT number.
        curve_mu, curve_hu = [], []
        for j in range(len(TISSUES) - 1):
            dens = 1.0 / ((1 - weights) / rho[j] + weights / rho[j + 1])
            m = dens[:, None] * ((1 - weights)[:, None] * mu_e[j] / rho[j]
                                 + weights[:, None] * mu_e[j + 1] / rho[j + 1])
            curve_mu.append(m)
            curve_hu.append(hu(m @ src_w, water_src))
        curve_mu = np.vstack(curve_mu)
        curve_hu = np.concatenate(curve_hu)
        out_e = np.zeros((len(HU_GRID), len(ENERGIES_KEV)))
        lo_hu, hi_hu = curve_hu[0], curve_hu[-1]
        for i, h in enumerate(HU_GRID):
            target_src = water_src * (1 + h / 1000.0)
            if h <= lo_hu:
                out_e[i] = mu_e[0] * target_src / (mu_e[0] @ src_w)
            elif h >= hi_hu:
                out_e[i] = mu_e[-1] * target_src / (mu_e[-1] @ src_w)
            else:
                k = int(np.searchsorted(curve_hu, h))
                out_e[i] = curve_mu[k] * target_src / (curve_mu[k] @ src_w)
        self.target_mu_e = out_e
        return out_e @ w_spec.T

    def _error_hu(self, x, i):
        """CT number error of fractions x at every CHECK_KVP."""
        return 1000.0 * (self.check_fil @ x - self.check_target[i]) / self.check_water

    def _best_single(self, i):
        """The one filament and fill (<= 1) with the smallest worst-voltage error; (x, error)."""
        best, best_err = None, np.inf
        t = self.target_mu[i] / self.mu_water
        for k in range(len(self.filaments)):
            m = self.fil_mu[:, k] / self.mu_water
            x = np.zeros(len(self.filaments))
            x[k] = min(1.0, t.sum() / m.sum())     # splits the error between 80 and 120 kVp
            err = np.abs(self._error_hu(x, i)).max()
            if err < best_err:
                best, best_err = x, err
        return best, best_err

    def _fit(self, i, use):
        """Fractions of the filaments in `use` (x >= 0, sum <= 1, the rest air) that fit the
        target's whole attenuation curve across both spectra, by relative error; a small cost
        term breaks ties away from high-Z fills."""
        t_e = self.target_mu_e[i]
        n = len(use)
        A = self.fil_mu_e[use].T * (self.fit_w / t_e)[:, None]
        A = np.hstack([A, np.zeros((len(t_e), 1))])            # air slack column
        A = np.vstack([A, 1e2 * np.ones(n + 1),                # sum of all fractions incl. air = 1
                       np.append(1e-3 * self.cost[use], 0.0)])
        b = np.append(self.fit_w, [1e2, 0.0])
        sol, _ = nnls(A, b, maxiter=2000)
        x = np.zeros(len(self.filaments))
        x[use] = sol[:n]
        return x / max(1.0, x.sum())

    def _solve_one(self, i):
        """The sparsest fractions within tolerance_hu, else the full mix.
        Returns (fractions, max relative error of the two effective attenuations)."""
        n = len(self.filaments)
        if self.target_mu_e[i].min() <= 0:
            return np.zeros(n), 0.0
        x, err = self._best_single(i)
        if err > self.tolerance_hu:
            pairs = [self._fit(i, list(p)) for p in combinations(range(n), 2)]
            errs = [np.abs(self._error_hu(p, i)).max() for p in pairs]
            j = int(np.argmin(errs))
            x = pairs[j] if errs[j] <= self.tolerance_hu else self._fit(i, list(range(n)))
        t = self.target_mu[i]
        return x, float(np.max(np.abs(self.fil_mu @ x - t) / t))

    def _fraction_table(self):
        fr = np.zeros((len(HU_GRID), len(self.filaments)))
        res = np.zeros(len(HU_GRID))
        for i in range(len(HU_GRID)):
            fr[i], res[i] = self._solve_one(i)
        # Four decimals: the web app uses the same table, so both write the same G-code.
        return np.round(fr, 4), res

    def solve(self, hu_image):
        """Filament volume fractions for each voxel, shape hu_image.shape + (filaments,)."""
        idx = np.clip(np.floor(np.asarray(hu_image) + 0.5).astype(int) - HU_GRID[0], 0, len(HU_GRID) - 1)
        return self.fractions[idx]

    def predicted_hu(self, fractions):
        """First-order CT number of a fraction map at each spectrum, shape (..., spectra)."""
        m = fractions @ self.fil_mu.T
        return hu(m, self.mu_water)

    def target_hu(self, hu_image):
        idx = np.clip(np.floor(np.asarray(hu_image) + 0.5).astype(int) - HU_GRID[0], 0, len(HU_GRID) - 1)
        return hu(self.target_mu[idx], self.mu_water)


class SingleFilamentBaseline(Solver):
    """PixelPrint-style reference: one filament per voxel (PLA, or stone-PLA for bone),
    fill set to match the 120 kVp CT number only."""

    def __init__(self, kvps=SPECTRA_KVP):
        super().__init__(filaments=[FILAMENTS[1], STONE], kvps=kvps, high_z_cost=(0, 0))

    def _solve_one(self, i):
        t = self.target_mu[i]
        if t.min() <= 0:
            return np.zeros(2), 0.0
        src = self.src
        pla, stone = self.fil_mu[:, 0], self.fil_mu[:, 1]
        x = np.zeros(2)
        if t[src] <= pla[src]:
            x[0] = t[src] / pla[src]
        else:
            x[1] = min(1.0, t[src] / stone[src])
        return x, float(np.max(np.abs(self.fil_mu @ x - t) / t))
