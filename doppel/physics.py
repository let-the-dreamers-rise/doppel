"""X-ray physics: tube spectra and linear attenuation of mixtures."""
import numpy as np
import xraydb

ENERGIES_KEV = np.arange(15.0, 141.0, 1.0)


def mass_fractions(formula):
    """Mass fractions from a {element: atom count} formula."""
    masses = {el: n * xraydb.atomic_mass(el) for el, n in formula.items()}
    total = sum(masses.values())
    return {el: m / total for el, m in masses.items()}


def blend(parts):
    """Mass-weighted blend of compositions: [(composition, weight), ...]."""
    out = {}
    for comp, w in parts:
        for el, f in comp.items():
            out[el] = out.get(el, 0.0) + w * f
    s = sum(out.values())
    return {el: f / s for el, f in out.items()}


def mu(composition, density, energies_kev=ENERGIES_KEV):
    """Linear attenuation coefficient (1/cm) on an energy grid."""
    e_ev = np.asarray(energies_kev) * 1e3
    mass_mu = sum(w * xraydb.mu_elam(el, e_ev) for el, w in composition.items())
    return density * mass_mu


def spectrum(kvp, al_mm=8.0, cu_mm=0.2, energies_kev=ENERGIES_KEV):
    """Kramers bremsstrahlung spectrum through Al + Cu filtration, energy-integrating weights.

    The default filtration gives mean detected energies of about 55 keV (80 kVp) and 72 keV
    (120 kVp), close to clinical scanners' effective energies.

    Returns detector weights (photons x energy), normalised to sum 1. A simple model:
    no characteristic lines, no anode heel, no bow-tie filter.
    """
    e = np.asarray(energies_kev, dtype=float)
    n = np.clip(kvp - e, 0, None) / e
    n *= np.exp(-mu({"Al": 1.0}, 2.70, e) * al_mm / 10.0 - mu({"Cu": 1.0}, 8.96, e) * cu_mm / 10.0)
    w = n * e
    return w / w.sum()


def effective_mu(mu_e, weights):
    """Spectrum-weighted attenuation, the first-order value a CT scanner reports."""
    return float(np.sum(mu_e * weights))
