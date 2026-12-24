"""CT volume -> print cells: resampling, body mask and per-cell toolhead choice.

A cell is one square of one layer. It gets one toolhead (3D error diffusion over the fractions)
and a line width set by the voxel's total fill, so the material mix and the density average out
over neighbouring cells and layers.
"""
import math

import numpy as np
from scipy.ndimage import binary_fill_holes, label

CELL_MM = (0.4, 0.8)      # printable cell size with a 0.4 mm nozzle
MIN_RATE = 0.15           # below this fill a cell is left empty (air)
BODY_HU = -500


def resample(vol, pixel_mm):
    """Split or average CT pixels in-plane until a cell is 0.4 to 0.8 mm; returns (vol, cell mm)."""
    lo, hi = CELL_MM
    if pixel_mm > hi:
        k = math.ceil(pixel_mm / hi)
        return vol.repeat(k, axis=1).repeat(k, axis=2), pixel_mm / k
    if pixel_mm < lo:
        k = math.ceil(lo / pixel_mm)
        z, y, x = vol.shape[0], vol.shape[1] // k * k, vol.shape[2] // k * k
        v = vol[:, :y, :x].reshape(z, y // k, k, x // k, k).astype(float).mean(axis=(2, 4))
        return v, pixel_mm * k
    return vol, pixel_mm


def body_mask(image):
    """The body above -500 HU with its holes filled: the largest region and any at least half its size
    (a second leg), without the CT couch."""
    lab, n = label(image > BODY_HU)
    if n == 0:
        return np.zeros(image.shape, bool)
    size = np.bincount(lab.ravel())
    size[0] = 0
    return binary_fill_holes(np.isin(lab, np.flatnonzero(2 * size >= size.max())))


def layer_index(n_slices, slice_mm, layer_mm):
    """Source slice of every printed layer."""
    layers = max(1, math.floor(n_slices * slice_mm / layer_mm + 0.5))
    return np.minimum((np.arange(layers) + 0.5) * layer_mm / slice_mm, n_slices - 1e-9).astype(int)


def dither(fractions):
    """Assign one toolhead per cell of a (layers, y, x, tools) fraction volume.

    Returns (tool, rate): tool is -1 for an empty cell, rate is the cell's fill. The part of the
    wanted mix a cell can't express goes to the next cell, line and layer (0.5, 0.3, 0.2).
    """
    L, Y, X, T = fractions.shape
    tool = np.full((L, Y, X), -1, dtype=np.int8)
    rate = np.zeros((L, Y, X))
    carry_layer = np.zeros((Y, X, T)).tolist()
    for l in range(L):
        carry_line = [[0.0] * T for _ in range(X)]
        for y in range(Y):
            err = [0.0] * T
            row = fractions[l, y].tolist()
            below = carry_layer[y]
            for x in range(X):
                f = row[x]
                total = sum(f)
                if total < MIN_RATE:
                    continue
                line, down = carry_line[x], below[x]
                want = [f[t] / total + err[t] + line[t] + down[t] for t in range(T)]
                k = want.index(max(want))
                want[k] -= 1.0
                err = [0.5 * w for w in want]
                carry_line[x] = [0.3 * w for w in want]
                below[x] = [0.2 * w for w in want]
                tool[l, y, x] = k
                rate[l, y, x] = min(total, 1.0)
    return tool, np.round(rate, 4)


def realized_fractions(tool, rate, n_tools):
    """Average realised fraction per tool over all cells (for checking the dither)."""
    return np.array([rate[tool == t].sum() / tool.size for t in range(n_tools)])
