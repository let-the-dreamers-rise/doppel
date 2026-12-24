"""Reading CT scans: a DICOM file or a folder of slices -> a volume in Hounsfield units."""
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pydicom


@dataclass
class Scan:
    hu: np.ndarray          # (slice, row, column)
    pixel_mm: float
    slice_mm: float
    kvp: float | None
    notes: list


def _numbers(ds, name, count):
    """The header's numbers, or None where the field is missing, empty or damaged."""
    try:
        v = np.atleast_1d(np.array(getattr(ds, name), dtype=float))
    except (AttributeError, TypeError, ValueError):
        return None
    return v if len(v) == count and np.isfinite(v).all() else None


def _number(ds, name, default):
    v = _numbers(ds, name, 1)
    return default if v is None else float(v[0])


def _position(ds):
    """Distance of a slice along the scan axis (mm), or None where the file doesn't say."""
    pos = _numbers(ds, "ImagePositionPatient", 3)
    if pos is None:
        return None
    row = _numbers(ds, "ImageOrientationPatient", 6)
    row = np.array([1.0, 0, 0, 0, 1, 0]) if row is None else row
    return float(np.dot(np.cross(row[:3], row[3:]), pos))


def _is_ct_slice(ds):
    spacing = _numbers(ds, "PixelSpacing", 2)
    return (getattr(ds, "Modality", "CT") == "CT" and "PixelData" in ds and spacing is not None and spacing.min() > 0
            and _number(ds, "Rows", 0) > 0 and _number(ds, "Columns", 0) > 0 and _number(ds, "SamplesPerPixel", 1) == 1)


def _hu(ds):
    try:
        pixels = ds.pixel_array
    except (AttributeError, KeyError, NotImplementedError, RuntimeError, ValueError) as e:
        raise ValueError(f"{Path(ds.filename).name}: the image couldn't be read ({str(e).splitlines()[0]}).") from None
    if pixels.ndim != 2:
        raise ValueError(f"{Path(ds.filename).name} holds several frames. Export one file per slice.")
    return pixels * _number(ds, "RescaleSlope", 1.0) + _number(ds, "RescaleIntercept", 0.0)


def load(path):
    """Read a slice or a folder (its largest CT series). Raises ValueError if there is none."""
    p = Path(path)
    if not p.exists():
        raise ValueError(f"{p} doesn't exist.")
    series, notes, skipped = defaultdict(list), [], 0
    for f in sorted(q for q in p.rglob("*") if q.is_file()) if p.is_dir() else [p]:
        try:
            ds = pydicom.dcmread(f)
        except pydicom.errors.InvalidDicomError:
            skipped += 1
            continue
        if not _is_ct_slice(ds):
            skipped += 1
            continue
        series[(str(getattr(ds, "SeriesInstanceUID", "")), ds.Rows, ds.Columns)].append(ds)
    if not series:
        raise ValueError(f"No CT slices found in {p}. A slice needs an image, its pixel size and the modality CT.")
    slices = max(series.values(), key=len)
    if len(series) > 1:
        notes.append(f"{len(series)} series found; using the largest ({len(slices)} slices)")
    if skipped:
        notes.append(f"{skipped} files skipped (not CT slices)")
    thick = abs(_number(slices[0], "SliceThickness", 0.0)) or 1.0
    where = [_position(s) for s in slices]
    if None in where:                                    # fall back to the order in the series
        where = [_number(s, "InstanceNumber", k) * thick for k, s in enumerate(slices)]
        if len(slices) > 1:
            notes.append(f"these slices don't say where they lie, so they are taken as {thick:.1f} mm apart")
    placed = {round(z, 3): s for z, s in zip(where, slices)}                 # one slice per position
    if len(placed) < len(slices):
        notes.append(f"{len(slices) - len(placed)} slices share a position with another and are left out")
    where = sorted(placed)
    slices = [placed[z] for z in where]

    first = slices[0]
    spacing = [float(v) for v in first.PixelSpacing]
    if abs(spacing[0] - spacing[1]) > 0.01 * spacing[0]:
        raise ValueError(f"Pixels aren't square ({spacing[0]} x {spacing[1]} mm).")
    if len(slices) > 1:
        gaps = np.diff(where)
        thick = float(np.median(gaps))
        if gaps.max() > 1.5 * thick:
            notes.append(f"slices are missing: the largest gap is {gaps.max():.1f} mm, "
                         f"the usual one {thick:.1f} mm")
    hu = np.stack([_hu(s) for s in slices]).astype(np.float32)
    kvp = _number(first, "KVP", 0.0) or None
    if kvp and abs(kvp - 120) > 1:
        notes.append(f"the scan was taken at {kvp:.0f} kVp; the material model assumes 120 kVp, "
                     "so bone numbers will be off")
    return Scan(hu, spacing[0], thick, kvp, notes)
