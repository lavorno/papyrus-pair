"""Compare texture at frozen disjoint validation blocks, without fitting peaks.

Both maps are evaluated by resampling the second reconstruction into
a full 40-cubed window in original coordinates. Source blocks are fetched
only on explicit request. Compare high-pass images to suppress soft shading.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import requests
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ndi

from papyrus_pair.mapping import displacement

if __package__:
    from .refit import DATA, community, read
    from .replay import load
else:
    from refit import DATA, community, read
    from replay import load


def window(data, row):
    key = np.asarray(row["key"])
    anchor = key * 64.0
    point = anchor + 31.5
    # The center shift is correct to first order. Evaluate the displacement
    # gradient as well, for the local variation across the full window.
    p = point[None] + np.vstack((np.zeros(3), np.eye(3), -np.eye(3)))
    direct = community(p, data)
    warped = displacement(p, data["model"])
    z = np.mgrid[12:52, 12:52, 12:52].astype(float)
    q = z.reshape(3, -1).T
    out = []
    for shifts in (direct, warped):
        delta = (shifts[1:4] - shifts[4:7]) * 0.5
        mid = shifts[0] - [row["initial_z"], 0, 0]
        pos = q + mid + (q - 31.5) @ delta
        if pos.min() < 0 or pos.max() > 63:
            raise ValueError("Required sample lies outside stored blocks")
        out.append(pos.T.reshape(z.shape))
    return out


def norm(a):
    q = a.astype("f")
    q -= ndi.gaussian_filter(q, 1.45, mode="reflect")
    r = q[3:-3, 3:-3, 3:-3]
    return (r - r.mean()) / max(0.001, float(r.std()))


def compare(data, row, x, y):
    q, r = window(data, row)
    a = norm(x[12:52, 12:52, 12:52])
    b, c = [
        norm(ndi.map_coordinates(y, v, order=1, output=np.float32, prefilter=False))
        for v in (q, r)
    ]
    score = [float((a * v).mean()) for v in (b, c)]
    views = [a, b, c, np.abs(a - b), np.abs(a - c)]
    return score, [v[:, 17, :] for v in views]


def representative(data):
    keep = [
        i
        for i, r in enumerate(data["validation"])
        if r["accepted"] and r["fixed"][0] < data["model"]["source_shape"][0] * 2 / 3 - 80
    ]
    # Pick the middle-height block in the non-reserved portion. Tie-break
    # on the original coordinates. No score used to choose a window.
    keys = sorted(keep, key=lambda i: data["validation"][i]["key"])
    return keys[len(keys) // 2]


def render(rows, out):
    width = 1376
    img = Image.new("RGB", (width, 215 + 203 * len(rows) + 99), "#fffdf7")
    draw = ImageDraw.Draw(img)
    ink = "#152f31"
    dim = "#486465"
    accent = "#096b60"

    def text(x, y, val, s=20, c=ink):
        draw.text((x, y), val, font=ImageFont.load_default(size=s), fill=c)

    text(44, 27, "PHerc.   /   Matched native reconstructions", 35)
    text(
        45,
        87,
        "XZ sections through fixed test blocks. Higher correlation means more shared fine detail in the 3D window.",
        22,
        dim,
    )
    text(
        45,
        120,
        "Darker residuals show closer agreement. The height rule selects the displayed windows without scores.",
        22,
        dim,
    )
    for x, heading in zip(
        [45, 279, 499, 720, 941, 1155],
        ["Validation site", "Original", "Affine", "Papyrus Pair", "Affine error", "Pair error"],
    ):
        text(x, 175, heading, 24, accent)
    for j, (s, key, score, tiles) in enumerate(rows):
        y = 219 + 203 * j
        text(45, y + 15, "PHerc. " + s, 25)
        text(45, y + 56, "Block Z, Y, X", 17, dim)
        text(45, y + 82, ", ".join(map(str, key)), 20)
        text(45, y + 125, f"{score[0]:.3f}  to  {score[1]:.3f}", 21, accent)
        for i, (x, im) in enumerate(zip([279, 499, 720, 941, 1155], tiles)):
            if i < 3:
                v = (im + 2.6) / 5.2
            else:
                v = im / 1.55
            raw = Image.fromarray(np.uint8(np.round(np.clip(v, 0.0, 1.0) * 255)))
            img.paste(raw.resize((170, 170), Image.Resampling.NEAREST), (x, y))
        draw.line((44, y + 185, 1331, y + 185), fill="#d5dedb", width=1)
    text(
        45,
        img.height - 84,
        "34 x 34 voxels per section. Intensity is locally standardized after a high-pass filter. Error is the absolute difference.",
        20,
        dim,
    )
    text(
        45,
        img.height - 53,
        "Vesuvius Challenge CT data, CC BY-NC 4.0. Numerical affine comparison by campbelltron1. See docs/CREDITS.md.",
        19,
        dim,
    )
    img.save(out)


def evaluate(data, session, cache, fetch, all_blocks, loader=load):
    choice = representative(data)
    scores = []
    example = None
    for i, r in enumerate(data["validation"]):
        if not r["accepted"] or (not all_blocks and i != choice):
            continue
        a, b = loader(r, data, 0, cache, session, fetch)
        q, tiles = compare(data, r, a, b)
        scores.append([i, *q])
        if i == choice:
            example = (data["scan"], r["key"], q, tiles)
    a = np.asarray(scores)
    summary = {
        "scan": data["scan"],
        "n": len(a),
        "selected": choice,
        "affine_mean": float(a[:, 1].mean()),
        "pair_mean": float(a[:, 2].mean()),
        "wins": int((a[:, 2] > a[:, 1]).sum()),
        "blocks": scores,
    }
    return summary, example


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cache", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--fetch", action="store_true")
    cli.add_argument("--all", action="store_true", help="Evaluate all accepted validation blocks")
    args = cli.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    summary = []
    rows = []
    with requests.Session() as session:
        for file in sorted(DATA.glob("????.json")):
            q, ex = evaluate(read(file.stem), session, args.cache, args.fetch, args.all)
            print(q["scan"], q["n"], q["affine_mean"], q["pair_mean"], q["wins"], flush=True)
            summary.append(q)
            rows.append(ex)
    render(rows, args.output / "texture.png")
    (args.output / "texture.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )


if __name__ == "__main__":
    main()
