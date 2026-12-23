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


def _position(ds):
    """Distance of a slice along the scan axis (mm)."""
    pos = getattr(ds, "ImagePositionPatient", None)
    if pos is None:
        return float(getattr(ds, "InstanceNumber", 0) or 0)
    row = np.array(getattr(ds, "ImageOrientationPatient", [1, 0, 0, 0, 1, 0]), dtype=float)
    return float(np.dot(np.cross(row[:3], row[3:]), np.array(pos, dtype=float)))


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
        if getattr(ds, "Modality", "CT") != "CT" or "PixelData" not in ds or "PixelSpacing" not in ds:
            skipped += 1
            continue
        series[(str(getattr(ds, "SeriesInstanceUID", "")), ds.Rows, ds.Columns)].append(ds)
    if not series:
        raise ValueError(f"No CT slices found in {p}.")
    slices = max(series.values(), key=len)
    if len(series) > 1:
        notes.append(f"{len(series)} series found; using the largest ({len(slices)} slices)")
    if skipped:
        notes.append(f"{skipped} files skipped (not CT slices)")
    slices = list({round(_position(s), 3): s for s in slices}.values())   # one per position
    slices.sort(key=_position)

    first = slices[0]
    spacing = [float(v) for v in first.PixelSpacing]
    if abs(spacing[0] - spacing[1]) > 0.01 * spacing[0]:
        raise ValueError(f"Pixels aren't square ({spacing[0]} x {spacing[1]} mm).")
    thick = float(getattr(first, "SliceThickness", None) or 1.0)
    if len(slices) > 1:
        gaps = np.diff([_position(s) for s in slices])
        thick = float(np.median(gaps))
        if gaps.max() > 1.5 * thick:
            notes.append(f"slices are missing: the largest gap is {gaps.max():.1f} mm, "
                         f"the usual one {thick:.1f} mm")
    hu = np.stack([s.pixel_array * float(getattr(s, "RescaleSlope", 1))
                   + float(getattr(s, "RescaleIntercept", 0)) for s in slices]).astype(np.float32)
    kvp = float(first.KVP) if getattr(first, "KVP", None) else None
    if kvp and abs(kvp - 120) > 1:
        notes.append(f"the scan was taken at {kvp:.0f} kVp; the material model assumes 120 kVp, "
                     "so bone numbers will be off")
    return Scan(hu, spacing[0], thick, kvp, notes)
