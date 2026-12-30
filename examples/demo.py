"""Download a published test mesh on request and transfer it in both directions."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np

from papyrus_pair import transfer_mesh
from papyrus_pair.io import load_mesh

INDEX = Path(__file__).with_name("meshes.json")


def run(scan, folder, fetch):
    info = json.loads(INDEX.read_text(encoding="utf8"))[scan]
    a = info["original"]
    b = info["december"]
    src = folder / scan / "input.tifxyz"
    out = folder / scan / "paired.tifxyz"
    back = folder / scan / "returned.tifxyz"
    if out.exists() or back.exists():
        raise FileExistsError("Use a new work directory for each run.")
    if not info["url"].startswith(
        "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc"
        + scan
        + "/segments/"
    ):
        raise ValueError("Unexpected source")
    for fn in ("meta.json", "x.tif", "y.tif", "z.tif"):
        file = src / fn
        count = info["sizes"][fn]
        if file.exists():
            data = file.read_bytes()
        elif fetch:
            with urlopen(info["url"] + fn, timeout=90) as r:
                data = r.read(count + 1)
        else:
            raise FileNotFoundError(
                "Use --fetch for public test inputs or supply the four input files."
            )
        if len(data) != count or hashlib.sha256(data).hexdigest() != info["sha256"][fn]:
            raise OSError("The public mesh appears to have changed")
        if not file.exists():
            src.mkdir(parents=True, exist_ok=True)
            with file.open("xb") as dest:
                dest.write(data)
    forward = transfer_mesh(src, out, a, b)
    reverse = transfer_mesh(out, back, b, a)
    x, m = load_mesh(src)
    y, t = load_mesh(back)
    if not np.array_equal(x[..., 0] >= 0, y[..., 0] >= 0) or m["scale"] != t["scale"]:
        raise ValueError("Grid changed")
    err = float(np.linalg.norm(x.astype(float) - y, axis=-1).max())
    if err > 0.004:
        raise ValueError("Unexpected round-trip error")
    print(scan, forward["written"], "vertices, maximum coordinate error", err, "voxel")
    data = {"scan": scan, "voxel_error": err, "forward": forward, "inverse": reverse}
    (folder / scan / "roundtrip.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    return data


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--fetch", action="store_true")
    cli.add_argument("--scan", choices=["0211", "1203", "1447", "all"], default="0211")
    args = cli.parse_args()
    for k in ["0211", "1203", "1447"] if args.scan == "all" else [args.scan]:
        run(k, args.folder, args.fetch)


if __name__ == "__main__":
    main()
