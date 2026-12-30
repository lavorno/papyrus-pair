"""Point mappings in voxel-center XYZ order.

Internal models use normalized ZYX, with output displacement in native voxels.
No ink predictions or image samples are used by this transformation.
"""

from __future__ import annotations

import hashlib
import json
from functools import lru_cache
from importlib.resources import files

import numpy as np
from scipy.interpolate import BSpline

BATCH = 32768
EPS = 1e-7


@lru_cache(maxsize=1)
def _index():
    records = json.loads(files("papyrus_pair").joinpath("models.json").read_text(encoding="utf8"))
    if records["format"] != "pair-1":
        raise ValueError("Incompatible transformation file")
    return records["scans"]


def list_scans():
    """Pair identifiers are volume timestamps, never segment or scan IDs."""
    for k, r in sorted(_index().items()):
        yield {
            "scroll": "PHerc" + k,
            "original": r["source"],
            "december": r["target"],
            "um": r["um"],
            "source_shape": r["source_shape"],
            "target_shape": r["target_shape"],
            "calibration": r["points"],
        }


def model_digest(r):
    raw = json.dumps(r, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(raw).hexdigest()


def lookup(source, target):
    """Both timestamps are required to prevent silent inversion and cross-scroll use."""
    for r in _index().values():
        if (str(source), str(target)) == (r["source"], r["target"]):
            return r, False
        if (str(target), str(source)) == (r["source"], r["target"]):
            return r, True
    raise ValueError(
        "No matched reconstruction pair. Supply two distinct volume timestamps from 'list'."
    )


@lru_cache(maxsize=2)
def _curve():
    nodes = np.r_[np.full(3, -1.0), np.linspace(-1.0, 1.0, 11), np.full(3, 1.0)]
    return BSpline(nodes, np.eye(len(nodes) - 4), 3, extrapolate=False)


def features(zyx, scale):
    """Normalized polynomial and cubic spline features of original positions."""
    z, y, x = ((zyx * scale - [9600.0, 3900.0, 3900.0]) / [8600.0, 3000.0, 3000.0]).T
    s = _curve()(np.clip(z, -1.0, 1.0))
    return np.column_stack(
        (
            np.ones_like(z),
            z,
            y,
            x,
            z * z,
            z * y,
            z * x,
            y * x,
            y * y,
            x * x,
            s,
            s * y[:, None],
            s * x[:, None],
        )
    )


def displacement(p, model):
    if model["kind"] != "warped" or model["axes"] != "ZYX":
        raise ValueError("Unexpected transform")
    return features(p, np.asarray(model["scale"], float)) @ np.asarray(model["beta"], float)


def _map(p, model, reverse):
    if not len(p):
        return p.copy()
    if not reverse:
        return p + displacement(p, model)
    q = p
    for _ in range(12):
        nxt = p - displacement(q, model)
        if np.max(np.abs(nxt - q)) < EPS:
            return nxt
        q = nxt
    raise ArithmeticError("Inverse did not converge")


def inside(q, shape):
    return np.all((q >= 0.0) & (q <= np.asarray(shape) - 1), axis=-1)


def mapped(points, model, reverse=False, allow_outside=False):
    """Internal batch. Points in XYZ order. Return XYZ plus a geometric audit."""
    p = np.asarray(points, dtype=np.float64)
    if p.ndim != 2 or p.shape[1] != 3 or not np.isfinite(p).all():
        raise ValueError("Expected a finite (n,3) XYZ array")
    a, b = (
        (model["target_shape"], model["source_shape"])
        if reverse
        else (model["source_shape"], model["target_shape"])
    )
    zyx = p[:, ::-1]
    if not inside(zyx, a).all():
        raise ValueError("Point outside the stated source image. Check timestamps and units.")
    if len(p) > BATCH:
        raise ValueError("Internal batch too large")
    q = _map(zyx, model, reverse)
    ok = inside(q, b)
    if not allow_outside and not ok.all():
        raise ValueError("Mapping leaves the target image. No clipping is performed.")
    old = q if reverse else zyx
    beyond = (old < model["minimum"]) | (old > model["maximum"])
    err = np.linalg.norm(_map(q, model, not reverse) - zyx, axis=1)
    if not np.isfinite(err).all() or err.max(initial=0.0) > 1e-5:
        raise ArithmeticError("Inverse check failed")
    checks = {
        "vertices": len(p),
        "beyond_z": int(beyond[:, 0].sum()),
        "beyond_box": int(beyond.any(1).sum()),
        "outside_target": int((~ok).sum()),
        "inverse_max": float(err.max(initial=0.0)),
    }
    return q[:, ::-1], checks


def transform(points, source, target):
    """Map a finite (...,3) XYZ array between two paired native volumes.

    Inputs and outputs must lie in the voxel-center boxes of their images.
    The result is float64. Use transfer_mesh to preserve holes in a TIFXYZ.
    """
    model, reverse = lookup(source, target)
    v = np.asarray(points)
    if v.ndim == 0 or v.shape[-1] != 3 or v.dtype.kind not in "fiu":
        raise ValueError("Expected numeric XYZ triples")
    a = v.reshape(-1, 3)
    out = np.empty(a.shape, dtype=np.float64)
    for i in range(0, len(a), BATCH):
        out[i : i + BATCH] = mapped(a[i : i + BATCH], model, reverse)[0]
    return out.reshape(v.shape)
