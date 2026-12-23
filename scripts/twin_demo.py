"""Reproduce the twin-CT comparison on pydicom's bundled spine slice (CT_small.dcm)."""
import numpy as np
import pydicom
from pydicom.data import get_testdata_file

from doppel import solve as S
from doppel import toolpath as TP
from doppel import twin as TW

d = pydicom.dcmread(get_testdata_file("CT_small.dcm"))
hu_img = d.pixel_array * float(d.RescaleSlope) + float(d.RescaleIntercept)
pix_mm = float(d.PixelSpacing[0])
px_cm = pix_mm / 10

sv, base = S.Solver(), S.SingleFilamentBaseline()
idx = np.clip(np.rint(hu_img).astype(int) - S.HU_GRID[0], 0, len(S.HU_GRID) - 1)
body = TP.body_mask(hu_img)[..., None]                  # air outside the patient isn't printed
mu_patient = sv.target_mu_e[idx] * body
mu_single = base.solve(hu_img) @ base.fil_mu_e * body

fr = (sv.solve(hu_img) * body)[None].repeat(15, axis=0)          # 3 mm slab of 0.2 mm layers
tool, rate = TP.dither(fr)
real = np.stack([np.where(tool == t, rate, 0) for t in range(4)], axis=-1).mean(axis=0)
mu_doppel = real @ sv.fil_mu_e

masks = {"soft tissue": (hu_img > -150) & (hu_img < 150) & body[..., 0],
         "spongy bone": (hu_img >= 150) & (hu_img < 600) & body[..., 0],
         "dense bone": (hu_img >= 600) & body[..., 0]}
pad = 24
for kvp in (80, 100, 120, 140):
    scans = {k: TW.scan(TW.pad(m, pad, 0.0), px_cm, kvp)[pad:-pad, pad:-pad]
             for k, m in [("patient", mu_patient), ("single", mu_single), ("doppel", mu_doppel)]}
    for name, mk in masks.items():
        row = []
        for k in ("single", "doppel"):
            e = scans[k][mk] - scans["patient"][mk]
            row.append(f"{k} bias {e.mean():+6.1f} MAE {np.abs(e).mean():5.1f}")
        print(f"{kvp} kVp {name:12s} " + " | ".join(row))
