"""Animated GIF of a bench_zoom --dump: the tested frames, the reference and where they differ.

usage: python tests/zoom_gif.py DUMP_DIR [RUN ...] [-o out.gif] [--scale N] [--ms MS]

DUMP_DIR is what ./bench_zoom --dump DUMP_DIR wrote.  RUN names a tested series by its file
prefix, e.g. f32_RK_CK5_adaptive_3e-05 (the files are RUN_<frame>.bin); without one, every
series in the dump becomes a row.  Each GIF frame shows, per row, the tested image, the
reference and a difference panel (pixels whose outcome differs from the reference in red), with
the zoom and the agreement printed above.

Colours: disk hits by radius in main's red/green/blue bands (cli_imagemaker.disk_colours), the
escaped sky as a grey checkerboard in (theta, phi) so lensing stays visible at any zoom, the
shadow black, nan rays magenta, rays out of steps yellow.
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from cli_imagemaker import disk_colours  # noqa: E402

# ray_outcome in cuda_ray.h
CAPTURED, ESCAPED, DISK_A, DISK_B, NONFINITE, TIMEOUT = 0, 1, 2, 3, -1, -2


def load(path):
    """(outcome, a, b, steps) arrays of shape (H, W) from a dump file (column-major, W = 2H)."""
    d = np.fromfile(path, dtype="<f8").reshape(-1, 4)
    H = int(round(np.sqrt(len(d) / 2)))
    W = len(d) // H
    d = d.reshape(W, H, 4).transpose(1, 0, 2)   # rows = image rows
    return d[..., 0].astype(int), d[..., 1], d[..., 2], d[..., 3]


def colour(outcome, a, b):
    rgb = np.zeros(outcome.shape + (3,), dtype=np.uint8)
    disk = (outcome == DISK_A) | (outcome == DISK_B)
    rgb[disk] = disk_colours(a[disk])
    sky = outcome == ESCAPED
    tiles = (np.floor(a[sky] / (np.pi / 18)) + np.floor(b[sky] / (np.pi / 18))) % 2   # 10 degree tiles
    rgb[sky] = np.where(tiles[:, None] == 0, 70, 120).astype(np.uint8)
    rgb[outcome == NONFINITE] = (255, 0, 255)
    rgb[outcome == TIMEOUT] = (255, 255, 0)
    return rgb


def diff_panel(img_rgb, outcome, ref_outcome):
    rgb = (img_rgb // 3).astype(np.uint8)   # dimmed image
    rgb[outcome != ref_outcome] = (255, 40, 40)
    return rgb


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("dump")
    ap.add_argument("runs", nargs="*")
    ap.add_argument("-o", "--output", default=None, help="GIF path (default: DUMP_DIR/zoom.gif)")
    ap.add_argument("--scale", type=int, default=2, help="pixel upscale factor (default 2)")
    ap.add_argument("--ms", type=int, default=700, help="milliseconds per frame (default 700)")
    args = ap.parse_args()

    dump = Path(args.dump)
    zooms = [float(z) for z in (dump / "zoom.txt").read_text().split()]
    nframes = len(zooms)
    runs = args.runs or sorted({re.sub(r"_\d+\.bin$", "", p.name) for p in dump.glob("f*_*.bin")})
    if not runs:
        sys.exit(f"no tested frames in {dump}")

    s = args.scale
    label_h = 14
    gif = []
    for f in range(nframes):
        ref = load(dump / f"ref_{f}.bin")
        ref_rgb = colour(*ref[:3])
        rows = []
        for run in runs:
            img = load(dump / f"{run}_{f}.bin")
            img_rgb = colour(*img[:3])
            agree = np.mean(img[0] == ref[0])
            panel = np.concatenate([img_rgb, ref_rgb, diff_panel(img_rgb, img[0], ref[0])], axis=1)
            panel = Image.fromarray(panel).resize((panel.shape[1] * s, panel.shape[0] * s), Image.NEAREST)
            row = Image.new("RGB", (panel.width, panel.height + label_h))
            row.paste(panel, (0, label_h))
            ImageDraw.Draw(row).text(
                (3, 1), f"{run}   zoom {zooms[f]:.3g}x   agree {agree * 100:.2f}%   | reference | differs",
                fill=(255, 255, 255))
            rows.append(row)
        frame = Image.new("RGB", (rows[0].width, sum(r.height for r in rows)))
        y = 0
        for r in rows:
            frame.paste(r, (0, y))
            y += r.height
        gif.append(frame.convert("P", palette=Image.ADAPTIVE, colors=256))

    out = Path(args.output) if args.output else dump / "zoom.gif"
    gif[0].save(out, save_all=True, append_images=gif[1:], duration=args.ms, loop=0)
    print(f"{out}: {nframes} frames, {len(runs)} run(s)")


if __name__ == "__main__":
    main()
