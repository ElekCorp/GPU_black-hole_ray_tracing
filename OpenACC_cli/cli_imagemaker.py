"""Turns the frame main writes (web_images/kep_cli.dat) into web_images/blackhole_cli.png.

The .dat file holds int32 MAGAS, int32 SZELES, then MAGAS*SZELES float32 values in column-major
order: the disk radius where the ray hit the disk, 0 if it fell in or escaped, -1 if it failed.
Disk hits are coloured in red, green and blue bands by radius.

usage: python cli_imagemaker.py [input.dat [output.png]]
"""
import sys

import numpy as np
from PIL import Image


def disk_colours(r):
    """RGB (uint8, shape r.shape + (3,)) of disk hits at radius r: red, green and blue bands."""
    T = np.asarray(r, dtype=np.float64) / 0.5 * 256 * 4
    band = (T // 256) % 3                    # which of red, green, blue
    shade = (255 - (T % 256) / 1.1).astype(np.uint8)
    rgb = np.zeros(T.shape + (3,), dtype=np.uint8)
    for c in range(3):
        rgb[..., c] = np.where(band == c, shade, 0)
    return rgb


def dat_to_image(path):
    with open(path, "rb") as f:
        magas, szeles = np.fromfile(f, dtype="<i4", count=2)
        x = np.fromfile(f, dtype="<f4", count=int(magas) * int(szeles))
    x = x.reshape(szeles, magas).T.astype(np.float64)   # rows = image rows

    rgb = np.zeros((magas, szeles, 3), dtype=np.uint8)
    hit = (x != 0) & (x != -1)
    rgb[hit] = disk_colours(x[hit])
    return Image.fromarray(rgb, "RGB")

if __name__ == "__main__":
    src = sys.argv[1] if len(sys.argv) > 1 else "./web_images/kep_cli.dat"
    dst = sys.argv[2] if len(sys.argv) > 2 else "./web_images/blackhole_cli.png"
    dat_to_image(src).save(dst)
