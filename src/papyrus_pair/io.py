"""Read-only input handling for VC3D TIFXYZ and CSV point lists."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import tifffile

from .mapping import BATCH, _map, inside, lookup, mapped, model_digest


def load_mesh(path):
    p = Path(path)
    meta = json.loads((p / "meta.json").read_text(encoding="utf8"))
    if meta.get("format") != "tifxyz":
        raise ValueError("Expected format tifxyz")
    scale = np.asarray(meta.get("scale"), float)
    if scale.shape != (2,) or not np.all(np.isfinite(scale) & (scale > 0)):
        raise ValueError("Missing or invalid grid scale")
    channels = []
    for k in "xyz":
        a = tifffile.imread(p / (k + ".tif"))
        if a.ndim != 2 or a.dtype.kind != "f" or a.dtype.itemsize != 4:
            raise ValueError("Expected three 2D float32 coordinate images")
        channels.append(a)
    return np.stack(channels, axis=-1), meta


def fingerprint(x):
    return hashlib.sha256(np.ascontiguousarray(x, dtype="<f4")).hexdigest()


def _record(source, target, r, back):
    return {
        "source": str(source),
        "target": str(target),
        "scroll": "PHerc" + r["scan"],
        "model_sha256": model_digest(r),
        "direction": "december_to_original" if back else "original_to_december",
        "um": r["um"],
        "vertices": 0,
        "beyond_z": 0,
        "beyond_box": 0,
        "outside_target": 0,
        "inverse_max": 0.0,
        "caution": "Geometric estimate only. Beyond counts refer to the original-space calibration bounds. Inspect CT alignment, especially near the ends.",
    }


def _add(rec, s):
    for k in ("vertices", "beyond_z", "beyond_box", "outside_target"):
        rec[k] += s[k]
    rec["inverse_max"] = max(rec["inverse_max"], s["inverse_max"])


def _mapped_grid(g, r, back, rec, drop):
    if g.ndim != 3 or g.shape[-1] != 3 or g.dtype.kind != "f":
        raise ValueError("Expected H x W x 3 float coordinates")
    flat = g.reshape(-1, 3)
    use = np.flatnonzero(~np.all(flat == -1.0, axis=1))
    if not len(use):
        raise ValueError("Empty mesh")
    out = np.full(flat.shape, -1.0, dtype="<f4")
    box = r["source_shape"] if back else r["target_shape"]
    worst = 0.0
    for i in range(0, len(use), BATCH):
        rows = use[i : i + BATCH]
        p = flat[rows].astype(float)
        q, checks = mapped(p, r, back, allow_outside=drop)
        _add(rec, checks)
        ok = inside(q[:, ::-1], box)
        out[rows[ok]] = q[ok]
        recovered = _map(out[rows[ok], ::-1].astype(float), r, not back)[:, ::-1]
        worst = max(worst, float(np.max(np.linalg.norm(p[ok] - recovered, axis=-1), initial=0.0)))
    if worst > 0.003:
        raise ArithmeticError("Unexpected float32 round-trip error")
    written = int((out[:, 0] >= 0).sum())
    if written == 0 or written + rec["outside_target"] != len(use):
        raise ValueError("Empty or unexpected output mask")
    rec.update(
        written=written,
        inverse_max_float32=worst,
        input_sha256=fingerprint(g),
        output_sha256=fingerprint(out),
    )
    return out.reshape(g.shape)


def transfer_mesh(src, dst, source, target, *, drop=False):
    """Create a *new* TIFXYZ, leaving the original untouched.

    Transform only valid vertices. By default, refuse if any point would
    leave the target. Set drop=True to replace those points with a hole.
    """
    r, back = lookup(source, target)
    src = Path(src).resolve(strict=True)
    dst = Path(dst).absolute()
    if dst.exists() or dst.is_symlink():
        raise FileExistsError(dst)
    if dst.resolve().is_relative_to(src):
        raise ValueError("Output must be outside input segment")
    g, meta = load_mesh(src)
    for key in ("volume", "volume_id", "volumeId"):
        if key in meta and str(meta[key]) != str(source):
            raise ValueError("Volume field disagrees with supplied source")
    if (src / "transfer.json").is_file():
        old = json.loads((src / "transfer.json").read_text(encoding="utf8"))
        if str(old["target"]) != str(source):
            raise ValueError("Source conflicts with transfer.json")
    rec = _record(source, target, r, back)
    out = _mapped_grid(g, r, back, rec, drop)
    ok = out[..., 0] >= 0
    tags = {
        "uuid": dst.name,
        "format": "tifxyz",
        "type": "seg",
        "scale": meta["scale"],
        "bbox": [out[ok].min(0).tolist(), out[ok].max(0).tolist()],
    }
    dst.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".pair-", dir=dst.parent) as work:
        p = Path(work) / "mapped"
        p.mkdir()
        for i, k in enumerate("xyz"):
            tifffile.imwrite(
                p / (k + ".tif"), out[..., i], metadata=None, photometric="minisblack"
            )
        for k, d in [("meta", tags), ("transfer", rec)]:
            (p / (k + ".json")).write_text(
                json.dumps(d, indent=2, allow_nan=False) + "\n", encoding="utf8"
            )
        clone, info = load_mesh(p)
        if info != tags or not np.array_equal(out, clone):
            raise OSError("Coordinate round trip failed")
        if dst.exists() or dst.is_symlink():
            raise FileExistsError(dst)
        p.rename(dst)
    return rec


def transfer_csv(src, dst, source, target):
    """Keep header order and extra fields unchanged. Reject out-of-bounds points."""
    r, back = lookup(source, target)
    rec = _record(source, target, r, back)
    src = Path(src)
    dst = Path(dst)
    if dst.exists() or dst.is_symlink():
        raise FileExistsError(dst)
    from itertools import islice

    with src.open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, strict=True)
        fields = next(reader, None)
        if not fields or len(set(fields)) != len(fields) or not set("xyz").issubset(fields):
            raise ValueError("Need unique headers including x,y,z")
        indices = [fields.index(k) for k in "xyz"]
        dst.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=".pair-", dir=dst.parent) as work:
            file = Path(work) / "mapped.csv"
            with file.open("x", encoding="utf8", newline="") as out:
                w = csv.writer(out)
                w.writerow(fields)
                while rows := list(islice(reader, BATCH)):
                    if any(len(row) != len(fields) for row in rows):
                        raise ValueError("CSV row length does not match its header")
                    coords = np.array([[row[i] for i in indices] for row in rows], float)
                    new, checks = mapped(coords, r, back)
                    _add(rec, checks)
                    for row, pos in zip(rows, new):
                        for i, v in zip(indices, pos):
                            row[i] = format(v, ".17g")
                        w.writerow(row)
            if not rec["vertices"]:
                raise ValueError("Empty point list")
            if dst.exists() or dst.is_symlink():
                raise FileExistsError(dst)
            file.rename(dst)
    return rec
