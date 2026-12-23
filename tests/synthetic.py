"""Write a small synthetic 3-slice CT series: python tests/synthetic.py FOLDER PIXEL_MM"""
import sys
from pathlib import Path

import numpy as np
from pydicom.dataset import Dataset, FileMetaDataset
from pydicom.sequence import Sequence
from pydicom.uid import CTImageStorage, ExplicitVRLittleEndian, generate_uid


def image(k, n=96):
    """A soft-tissue disc with a bone ring, an air pocket and a couch line under it (HU)."""
    y, x = np.mgrid[:n, :n]
    r = np.hypot(y - n * 0.45, x - n / 2)
    hu = np.full((n, n), -1000)
    hu[r < n * 0.36] = 45
    hu[(r < n * 0.2) & (r > n * 0.13)] = 900 + 60 * k
    hu[r <= n * 0.13] = 260 + 15 * k
    hu[int(n * 0.45) - 3:int(n * 0.45) + 3, n // 2 - 3:n // 2 + 3] = -950
    hu[n - 6:n - 3] = 150
    return hu + (7 * x + 13 * y + 5 * k) % 23 - 11


def write(folder, pixel_mm, count=3, spacing=1.5, kvp=120):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    uid = generate_uid()
    for k in range(count):
        ds = Dataset()
        ds.file_meta = FileMetaDataset()
        ds.file_meta.TransferSyntaxUID = ExplicitVRLittleEndian
        ds.SOPClassUID = ds.file_meta.MediaStorageSOPClassUID = CTImageStorage
        ds.SOPInstanceUID = ds.file_meta.MediaStorageSOPInstanceUID = generate_uid()
        ds.SeriesInstanceUID, ds.Modality, ds.KVP = uid, "CT", kvp
        ref = Dataset()                          # an undefined-length sequence, as scanners write
        ref.ReferencedSOPInstanceUID = generate_uid()
        ref.is_undefined_length_sequence_item = True
        ds.ReferencedImageSequence = Sequence([ref])
        ds["ReferencedImageSequence"].is_undefined_length = True
        px = (image(k) + 1024).astype(np.uint16)
        ds.Rows, ds.Columns = px.shape
        ds.PixelSpacing, ds.SliceThickness = [pixel_mm, pixel_mm], 2.0
        ds.ImagePositionPatient = [0, 0, -spacing * k]
        ds.ImageOrientationPatient = [1, 0, 0, 0, 1, 0]
        ds.SamplesPerPixel, ds.PhotometricInterpretation = 1, "MONOCHROME2"
        ds.BitsAllocated, ds.BitsStored, ds.HighBit, ds.PixelRepresentation = 16, 12, 11, 0
        ds.RescaleSlope, ds.RescaleIntercept = 1, -1024
        ds.PixelData = px.tobytes()
        ds.save_as(folder / f"{(k * 7) % 10}.dcm", enforce_file_format=True)


if __name__ == "__main__":
    write(sys.argv[1], float(sys.argv[2]))
