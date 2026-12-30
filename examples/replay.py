"""Replay measured shifts from pinned ranges of the lossless public CT.

Default behavior is offline. Pass --fetch to allow downloading the requested
compressed blocks, which are verified before decoding and stored by digest.
"""

from __future__ import annotations

import argparse
import hashlib
import re
import time
from pathlib import Path

import numpy as np
import requests
from vc_delta3d import decompress

if __package__:
    from .peak import match
    from .refit import read
else:
    from peak import match
    from refit import read

HOST = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"


def download(session, url, start, count, total):
    key = f"bytes={start}-{start + count - 1}"
    for i in range(4):
        try:
            with session.get(
                url,
                headers={"Range": key, "Accept-Encoding": "identity"},
                stream=True,
                timeout=(14, 65),
                allow_redirects=False,
            ) as r:
                r.raise_for_status()
                wanted = f"bytes {start}-{start + count - 1}/{total}"
                if r.status_code != 206 or r.headers.get("Content-Range") != wanted:
                    raise OSError("Expected the pinned S3 byte range")
                data = r.raw.read(count + 1)
                if len(data) != count:
                    raise OSError("Wrong response length")
                return data
        except (OSError, requests.RequestException):
            if i == 3:
                raise
            time.sleep(1 + i)
    raise RuntimeError("Exhausted download attempts")


def block(session, prefix, source, root, fetch):
    if len(source) == 2 and source[1] is None:
        return np.zeros((64,) * 3, np.uint8)
    _, path, off, n, total, digest = source
    if not (
        re.fullmatch(r"PHerc[0-9]{4}/volumes/[A-Za-z0-9.\-_]+/[02]/", prefix)
        and re.fullmatch(r"[0-9]+/[0-9]+/[0-9]+", path)
        and re.fullmatch("[0-9a-f]{64}", digest)
        and 0 < n <= 500000
        and 0 <= off <= total - n
    ):
        raise ValueError("Invalid public block address")
    dst = root / (digest + ".d3")
    if dst.is_file():
        payload = dst.read_bytes()
    elif fetch:
        payload = download(session, HOST + prefix + "c/" + path, off, n, total)
    else:
        raise FileNotFoundError(
            f"Missing verified block {digest}. Pass --fetch to retrieve the selected CT."
        )
    if len(payload) != n or hashlib.sha256(payload).hexdigest() != digest:
        raise OSError("Block hash or length mismatch")
    x = np.frombuffer(decompress(payload, 64**3), "u1").reshape((64,) * 3)
    if fetch and not dst.exists():
        dst.parent.mkdir(parents=True, exist_ok=True)
        t = dst.with_suffix(".part")
        t.write_bytes(payload)
        t.replace(dst)
    return x


def load(row, data, level, folder, session, fetch):
    a, b = data["sources"][str(level)]
    ref = block(session, a, row["original"][0], folder, fetch)
    pieces = [block(session, b, r, folder, fetch) for r in row["moving"]]
    skip = row["initial_z"] % 64
    moving = np.concatenate(pieces, axis=0)[skip : skip + 64]
    if moving.shape != ref.shape:
        raise ValueError("Wrong overlap")
    return ref, moving


def measure(row, data, level, ref, moving):
    method = data["method"]
    if level == 0 and min(np.mean(ref > 0), np.mean(moving > 0)) < 0.7:
        if row["accepted"] or row.get("reason") != "mask":
            raise ValueError("Validity changed")
        return 0.0
    if level == 0:
        result = match(
            ref,
            moving,
            radii=tuple(method["native_search"]),
            width=48,
            band=method["native_primary"],
        )
        test = match(
            ref,
            moving,
            guess=result["coarse"],
            width=48,
            band=method["native_secondary"],
            sigma=2.6,
        )
        shift = np.asarray(result["offset"]) + [row["initial_z"], 0.0, 0.0]
        second = np.asarray(test["offset"]) + [row["initial_z"], 0.0, 0.0]
        if not np.allclose(second, row["alternate_estimate"], atol=0.0002, rtol=0.0):
            raise ValueError("Secondary band mismatch")
        point = np.array(row["key"]) * 64.0 + result["center"]
        accepted = (
            result["score"] >= method["native_score"]
            and result["min_curve"] >= method["native_minimum"]
        )
    else:
        result = match(ref, moving, radii=tuple(method["first_pass"]))
        shift = np.asarray(result["offset"]) * 4.0
        point = (np.array(row["key"]) * 64.0 + result["center"]) * 4.0 + 1.5
        z, xy = method["coarse_range"]
        accepted = (
            result["score"] >= method["coarse_score"]
            and result["min_curve"] >= method["coarse_minimum"]
            and result["height"] >= method["coarse_height"]
            and result["sites"] > result["size"] ** 3 * method["coarse_content"]
            and abs(shift[0]) < z
            and max(abs(shift[1:])) < xy
        )
    err = float(np.linalg.norm(shift - row["estimate"]))
    if (
        not np.array_equal(point, row["fixed"])
        or bool(accepted) != row["accepted"]
        or err > 0.0004
    ):
        raise ValueError(("Measured shift or exclusion changed", row["key"], err))
    return err


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", help="Four digit identifier, e.g. 0211")
    p.add_argument("folder", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument(
        "--all",
        action="store_true",
        help="All points of this scan. Default is one at each resolution.",
    )
    p.add_argument("--index", type=int, default=0)
    args = p.parse_args()
    if not re.fullmatch("[0-9]{4}", args.scan) or args.index < 0 or (args.all and args.index):
        p.error("Invalid scan or point choice")
    data = read(args.scan)
    with requests.Session() as session:
        for key, level in [("landmarks", 2), ("validation", 0)]:
            rows = data[key] if args.all else [data[key][args.index]]
            peak = 0.0
            for i, row in enumerate(rows):
                x, y = load(row, data, level, args.folder, session, args.fetch)
                peak = max(peak, measure(row, data, level, x, y))
                if (i + 1) % 100 == 0 or i + 1 == len(rows):
                    print(key, i + 1, len(rows), "max error", peak, flush=True)


if __name__ == "__main__":
    main()
