"""Extract resolved spots from Fig. 3(d) of Bach et al., arXiv:1210.6243.

Usage: python3 digitize_bach.py /path/to/1210.6243.pdf
Requires Poppler pdfimages, Pillow, NumPy and SciPy. Pixel coordinates refer
to the upper-left corner of the published panel. This is figure digitization.
"""

import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from PIL import Image
from scipy import ndimage


PDF_SHA = "3ff2f5358b25586e10469081d9b0a6e07671cced9d3f3a5074e55f5f6c749c74"
JPEG_SHA = "2fa10bbda640e8e7c18296cae6ce74eee6d42bbd6a318418f5b805ac785d3ca9"


def main(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError("The PDF differs from the cited preprint. Check the edition.")
    with tempfile.TemporaryDirectory() as tmp:
        prefix = Path(tmp) / "image"
        subprocess.run(["pdfimages", "-f", "8", "-l", "8", "-j", str(pdf), str(prefix)], check=True)
        jpg = prefix.with_name("image-000.jpg")
        if hashlib.sha256(jpg.read_bytes()).hexdigest() != JPEG_SHA:
            raise ValueError("The figure JPEG differs from the cited source.")
        with Image.open(jpg) as im:
            gray = np.asarray(im.convert("L"))
    # Row 1435 is the first line after the white divider preceding panel (d).
    panel = gray[1435:1841, :]
    assert panel.shape == (406, 900)
    result = Path(__file__).with_name("bach-3d-centers.csv")
    with result.open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(("threshold", "x_px", "y_px", "area_px"))
        for threshold in (55, 80, 110):
            mask = panel > threshold
            labels, n = ndimage.label(mask, structure=np.ones((3, 3), dtype=int))
            areas = np.bincount(labels.ravel(), minlength=n + 1)[1:]
            ids = np.flatnonzero((areas >= 6) & (areas <= 50)) + 1
            centers = ndimage.center_of_mass(mask, labels, ids)
            for index, (y, x) in zip(ids, centers):
                # Apply identical rectangular windows in each half. This excludes lettering.
                if 10 <= x < 890 and (48 <= y < 198 or 208 <= y < 358):
                    out.writerow((threshold, f"{x:.5f}", f"{y:.5f}", areas[index - 1]))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
