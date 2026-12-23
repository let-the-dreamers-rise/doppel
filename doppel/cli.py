"""Command line: `doppel make` turns a CT scan into U1 G-code, `doppel check` inspects G-code."""
import argparse
import sys
from pathlib import Path

import numpy as np

from .check import check
from .ct import load
from .materials import FILAMENTS
from .solve import Solver
from .toolpath import body_mask, dither, layer_index, realized_fractions, resample
from .u1 import PrintSettings, write


def _numbers(text, sep, count, option):
    try:
        values = [int(v) for v in text.split(sep)]
    except ValueError:
        values = []
    if len(values) != count:
        raise ValueError(f"{option} needs {count} whole numbers with '{sep}' between them, not {text!r}.")
    return values


def make(args):
    if args.slab_mm is not None and args.slab_mm <= 0:
        raise ValueError("--slab-mm must be above 0.")
    if not 0.08 <= args.layer_mm <= 0.28:
        raise ValueError("--layer-mm must be between 0.08 and 0.28 for the U1's 0.4 mm nozzle.")
    if args.base_layers < 0 or args.tolerance < 0:
        raise ValueError("--base-layers and --tolerance can't be negative.")
    if not Path(args.out).resolve().parent.is_dir():
        raise ValueError(f"The folder {Path(args.out).resolve().parent} doesn't exist.")
    scan = load(args.ct)
    for n in scan.notes:
        print("note:", n)
    vol = scan.hu
    if args.slices:
        a, b = _numbers(args.slices, ":", 2, "--slices")
        if not 1 <= a <= b <= len(vol):
            raise ValueError(f"--slices {args.slices} is outside the scan: use first:last within 1:{len(vol)}.")
        vol = vol[a - 1:b]
    if args.crop:
        x, y, w, h = _numbers(args.crop, ",", 4, "--crop")
        if x < 0 or y < 0 or w < 1 or h < 1 or x + w > vol.shape[2] or y + h > vol.shape[1]:
            raise ValueError(f"--crop {args.crop} is outside the {vol.shape[2]} x {vol.shape[1]} image.")
        vol = vol[:, y:y + h, x:x + w]
    vol, cell = resample(vol, scan.pixel_mm)
    mask = np.ones(vol.shape, bool) if args.keep_all else np.stack([body_mask(s) for s in vol])
    if not mask.any():
        raise ValueError("No tissue found: every voxel is air.")
    if not args.crop:                                    # trim the empty border
        ys, xs = np.where(mask.any(axis=0))
        box = np.s_[:, ys.min():ys.max() + 1, xs.min():xs.max() + 1]
        vol, mask = vol[box], mask[box]

    st = PrintSettings(layer_mm=args.layer_mm, base_layers=args.base_layers)
    slab = args.slab_mm or scan.slice_mm
    index = layer_index(len(vol), slab, st.layer_mm)
    fractions = Solver(tolerance_hu=args.tolerance).solve(vol)
    fractions[~mask] = 0
    tool, rate = dither(fractions[index])
    text, info = write(tool, rate, cell, st, footprint=mask.any(axis=0),
                       names=[f.name for f in FILAMENTS])
    report = check(text)
    Path(args.out).write_text(text)

    w, d, h = info["size_mm"]
    print(f"{len(vol)} slices -> {info['layers']} layers, {w:.0f} x {d:.0f} x {h:.1f} mm")
    print(f"about {info['minutes'] / 60:.1f} h after start-up, {info['tool_changes']} tool changes")
    real = realized_fractions(tool, rate, len(FILAMENTS))
    for f, r, mm in zip(FILAMENTS, real, info["filament_mm"]):
        grams = mm * 2.405e-3 * f.density
        print(f"  T{f.toolhead} {f.name:14s} {100 * r:5.1f} % of the volume, {grams:6.1f} g")
    print(f"wrote {args.out}")
    return _show(report)


def _show(report):
    if report.ok:
        print(f"check: {report.moves:,} moves, inside the U1's bed, height, temperature and flow limits")
        return 0
    print(f"check: {len(report.problems)} problems")
    for p in report.problems[:20]:
        print("  " + p)
    return 1


def main(argv=None):
    ap = argparse.ArgumentParser(prog="doppel", description="CT scan to a spectrally matched phantom "
                                 "for the Snapmaker U1. Research software, not a medical device.")
    sub = ap.add_subparsers(dest="command", required=True)
    m = sub.add_parser("make", help="CT scan to G-code")
    m.add_argument("ct", help="DICOM file or folder")
    m.add_argument("-o", "--out", default="phantom.gcode")
    m.add_argument("--slab-mm", type=float, help="printed thickness per CT slice (default: true spacing)")
    m.add_argument("--slices", metavar="A:B", help="first and last slice, counted from 1")
    m.add_argument("--crop", metavar="X,Y,W,H", help="region in CT pixels")
    m.add_argument("--layer-mm", type=float, default=0.2)
    m.add_argument("--base-layers", type=int, default=2, help="solid PLA layers under the phantom")
    m.add_argument("--tolerance", type=float, default=20.0, metavar="HU",
                   help="use fewer filaments per voxel where they stay this close (0: always mix)")
    m.add_argument("--keep-all", action="store_true", help="keep the couch and other loose objects")
    c = sub.add_parser("check", help="check a G-code file against the U1's limits")
    c.add_argument("gcode")
    args = ap.parse_args(argv)
    try:
        if args.command == "check":
            text = Path(args.gcode).read_text(errors="replace")
            if not text.strip():
                raise ValueError(f"{args.gcode} is empty.")
            return _show(check(text))
        return make(args)
    except (ValueError, OSError) as e:
        print(f"doppel: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
