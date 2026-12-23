"""Digital-twin CT: polychromatic projection, water beam-hardening correction and FBP.

Scans an attenuation map mu(x, y, E) the way an energy-integrating scanner would, so the
patient and a printed phantom can be compared at each tube voltage on equal terms.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from skimage.transform import iradon, radon

from .materials import WATER
from .physics import ENERGIES_KEV, mu, spectrum

BIN_KEV = 5


def _bins(kvp):
    """Coarse energy bins: (indices into ENERGIES_KEV per bin, weight per bin)."""
    w = spectrum(kvp)
    edges = np.arange(ENERGIES_KEV[0], kvp + BIN_KEV, BIN_KEV)
    groups, weights = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        idx = np.where((ENERGIES_KEV >= lo) & (ENERGIES_KEV < hi))[0]
        if len(idx) and w[idx].sum() > 0:
            groups.append(idx)
            weights.append(w[idx].sum())
    weights = np.array(weights)
    return groups, weights / weights.sum()


def scan(mu_map, pixel_cm, kvp, n_angles=360, blur_mm=0.5):
    """Reconstructed CT numbers (HU) of a mu(y, x, E) map at one tube voltage.

    blur_mm is the detector and focal-spot blur (Gaussian sigma), which sets the scanner's
    resolution; it is applied to every scan alike, patient included."""
    groups, weights = _bins(kvp)
    theta = np.linspace(0.0, 180.0, n_angles, endpoint=False)
    water_e = mu(WATER, 1.0)
    intensity = None
    water_bin = []
    for idx, wt in zip(groups, weights):
        m = mu_map[..., idx].mean(axis=-1)
        p = radon(m, theta=theta, circle=False) * pixel_cm
        term = wt * np.exp(-p)
        intensity = term if intensity is None else intensity + term
        water_bin.append(water_e[idx].mean())
    water_bin = np.array(water_bin)
    sigma_px = blur_mm / (pixel_cm * 10.0)
    if sigma_px > 0:
        intensity = gaussian_filter1d(intensity, sigma_px, axis=0)
    proj = -np.log(np.clip(intensity, 1e-12, None))
    # Water beam-hardening correction: map measured log-attenuation to water path length.
    lengths = np.linspace(0, 60, 601)
    water_proj = -np.log(np.exp(-np.outer(lengths, water_bin)) @ weights)
    mu_w = float(water_bin @ weights)  # reference water attenuation (first order)
    water_len = np.interp(proj, water_proj, lengths)
    recon = iradon(water_len * mu_w, theta=theta, circle=False, filter_name="ramp",
                   output_size=mu_map.shape[0]) / pixel_cm
    return 1000.0 * (recon - mu_w) / mu_w


def pad(image, pad_px, fill):
    return np.pad(image, ((pad_px, pad_px), (pad_px, pad_px)) + ((0, 0),) * (image.ndim - 2),
                  constant_values=fill)
