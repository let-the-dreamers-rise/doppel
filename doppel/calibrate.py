"""Calibration: a coupon print, its CT readings, and the filament densities they imply.

A pad printed at a known fill should attenuate `fill x density` times as much as the filament's
mass attenuation. So its CT number gives the density each filament really prints at, and the
solver uses that instead of the vendor's value.
"""
import csv
import json
from pathlib import Path

import numpy as np

from .materials import FILAMENTS, WATER
from .physics import effective_mu, mu, spectrum

FILLS = (1.0, 0.6, 0.3)
PAD_MM, GAP_MM, CELL_MM, HEIGHT_MM = 15.0, 5.0, 0.5, 9.6
KVP_RANGE = (70, 140)
DENSITY_RANGE = (0.5, 1.5)      # outside this, a reading or a toolhead was mixed up
FORMAT = "doppel-calibration"


def coupon(layer_mm=0.2):
    """The coupon as (tool, rate, cell_mm, footprint): toolheads T0 to T3 along x, fills along y."""
    pad, gap = round(PAD_MM / CELL_MM), round(GAP_MM / CELL_MM)
    step = pad + gap
    shape = (gap + step * len(FILLS), gap + step * len(FILAMENTS))
    tool, rate = np.full(shape, -1, np.int8), np.zeros(shape)
    for j, fill in enumerate(FILLS):
        for t in range(len(FILAMENTS)):
            box = np.s_[gap + j * step:gap + j * step + pad, gap + t * step:gap + t * step + pad]
            tool[box], rate[box] = t, fill
    layers = round(HEIGHT_MM / layer_mm)
    return (np.repeat(tool[None], layers, axis=0), np.repeat(rate[None], layers, axis=0), CELL_MM,
            np.ones(shape, bool))


def densities(readings, kvp):
    """Printed density of each filament as a share of the built-in one, from (toolhead, fill, HU)
    readings at one tube voltage: the least-squares slope through air. 1 where nothing was read.
    Raises ValueError on a reading that can't be right."""
    if not KVP_RANGE[0] <= kvp <= KVP_RANGE[1]:
        raise ValueError(f"The tube voltage must be {KVP_RANGE[0]} to {KVP_RANGE[1]} kVp, not {kvp:g}.")
    if not readings:
        raise ValueError("There are no readings yet.")
    w = spectrum(kvp)
    water = effective_mu(mu(WATER, 1.0), w)
    num, den = np.zeros(len(FILAMENTS)), np.zeros(len(FILAMENTS))
    for t, fill, hu in readings:
        if t not in range(len(FILAMENTS)):
            raise ValueError(f"There is no toolhead T{t}.")
        if not (0 < fill <= 1 and np.isfinite(hu)):
            raise ValueError(f"T{t}: the fill must be between 0 and 1 and the CT number a number.")
        f = FILAMENTS[t]
        expected = fill * effective_mu(mu(f.composition, f.density), w)
        num[t] += expected * water * (1 + hu / 1000)
        den[t] += expected ** 2
    out = np.divide(num, den, out=np.ones(len(FILAMENTS)), where=den > 0)
    lo, hi = DENSITY_RANGE
    for f, d in zip(FILAMENTS, out):
        if not lo <= d <= hi:
            raise ValueError(f"T{f.toolhead} {f.name} would print at {100 * d:.0f}% of its usual density. "
                             "Check that reading, and that the right filament was on that toolhead.")
    return np.round(out, 4)


def read_csv(path):
    """(toolhead, fill, HU) rows from a CSV with the columns toolhead, fill and hu; fill in 0-1 or %."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f, skipinitialspace=True))
    if not rows:
        raise ValueError(f"{path} holds no readings.")
    out = []
    for n, row in enumerate(rows, 2):
        row = {(k or "").strip().lower(): (v or "").strip() if isinstance(v, str) else "" for k, v in row.items()}
        try:
            fill = float(row["fill"].rstrip("%"))
            out.append((int(row["toolhead"].upper().lstrip("T")), fill / 100 if fill > 1 else fill, float(row["hu"])))
        except (KeyError, ValueError):
            raise ValueError(f"{path}, line {n}: expected toolhead, fill and hu, such as T1,60,-310.") from None
    return out


def save(path, readings, kvp):
    """Write a calibration file, which the web app reads too; returns the densities."""
    d = densities(readings, kvp)
    Path(path).write_text(json.dumps({"format": FORMAT, "version": 1, "kvp": kvp, "readings": [list(r) for r in readings],
                                      "density": d.tolist()}, indent=1))
    return d


def load(path):
    """Densities from a calibration file, worked out again from its readings."""
    try:
        c = json.loads(Path(path).read_text(encoding="utf-8"))
        if c["format"] != FORMAT:
            raise ValueError
        if not c["readings"]:
            raise ValueError
        readings, kvp = [(int(t), float(f), float(h)) for t, f, h in c["readings"]], float(c["kvp"])
    except (KeyError, TypeError, ValueError):
        raise ValueError(f"{path} isn't a DOPPEL calibration file.") from None
    return densities(readings, kvp)
