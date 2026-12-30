"""Refit the published point mappings from the frozen input table.

The given coordinates and comparison shifts are CT measurements, not labels.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from papyrus_pair.mapping import displacement, features, lookup, model_digest

DATA = Path(__file__).resolve().parents[1] / "docs" / "pairs"


def read(scan):
    raw = json.loads((DATA / (scan + ".json")).read_text(encoding="utf8"))
    model = raw["model"]
    ref, reverse = lookup(model["source"], model["target"])
    if reverse or model_digest(model) != model_digest(ref):
        raise ValueError("Measurement and model inventories disagree")
    return raw


def fit(p, d, scale):
    a = features(p, scale)
    weights = np.ones(len(d))
    for _ in range(18):
        b = np.clip(weights, 0.0001, 1.0)
        v = a.T * b
        reg = np.full(a.shape[1], 0.12)
        reg[:4] = 1.0e-8
        beta = np.linalg.solve(v @ a + np.diag(reg), v @ d)
        residual = np.linalg.norm(a @ beta - d, axis=1)
        spread = max(0.16, 2.0 * np.median(residual))
        weights = 1.0 / np.sqrt(1.0 + (residual / spread) ** 4)
    return beta


def controls(rows):
    good = [r for r in rows if r["accepted"]]
    p = np.array([r["fixed"] for r in good])
    d = np.array([r["estimate"] for r in good])
    u = np.array([r["key"][0] for r in good])
    return p, d, u


def check_selection(raw):
    low = raw["landmarks"]
    native = raw["validation"]
    for r in [low, native]:
        keys = np.asarray([t["key"] for t in r])
        if len(keys) != len(np.unique(keys, axis=0)):
            raise ValueError("Duplicate point")
    train = {tuple(t["key"]) for t in low}
    for r in native:
        z, y, x = np.asarray(r["key"]) // 4
        if any((z + i, y, x) in train for i in (-1, 0, 1)):
            raise ValueError("Spatial overlap")
        if r["key"][1] % 4 not in (1, 2) or r["key"][2] % 4 not in (1, 2):
            raise ValueError("Invalid lateral buffer")
    return True


def community(p, raw):
    m = np.eye(4)
    m[:3] = np.asarray(raw["baseline"]["community"])
    inv = np.linalg.inv(m)
    return (p[:, ::-1] @ inv[:3, :3].T + inv[:3, 3])[:, ::-1] - p


def metric(a):
    dist = np.linalg.norm(a, axis=-1)
    return {
        "n": len(dist),
        "median": float(np.median(dist)),
        "p95": float(np.percentile(dist, 95)),
        "maximum": float(dist.max()),
        "rmse": float(np.sqrt((dist * dist).mean())),
        "over_1": int((dist > 1).sum()),
        "over_2": int((dist > 2).sum()),
        "axis_mae": np.mean(abs(a), axis=0).tolist(),
    }


def compare(p, d, c, f):
    one = c - d
    two = f - d
    return {
        "identity": metric(-d),
        "community": metric(one),
        "mapped": metric(two),
        "wins": int((np.linalg.norm(two, axis=-1) < np.linalg.norm(one, axis=-1)).sum()),
    }


def replay(raw):
    check_selection(raw)
    model = raw["model"]
    scale = np.asarray(model["scale"])
    p, d, u = controls(raw["landmarks"])
    if len(p) != model["points"]:
        raise ValueError("Landmark count changed")
    quat = fit(p, d, scale)
    discrepancy = float(np.max(abs(quat - np.asarray(model["beta"]))))
    if discrepancy > 1.0e-6:
        raise ValueError("Coefficient drift")
    pred = np.empty_like(p)
    for parity in [0, 1]:
        held = u % 2 == parity
        pred[held] = features(p[held], scale) @ fit(p[~held], d[~held], scale)
    low = compare(p, d, community(p, raw), pred)
    p, d, u = controls(raw["validation"])
    second = np.array([r["alternate_estimate"] for r in raw["validation"] if r["accepted"]])
    base = community(p, raw)
    new = displacement(p, model)
    return {
        "scan": raw["scan"],
        "calibration_total": len(raw["landmarks"]),
        "coarse_alternating": low,
        "validation_total": len(raw["validation"]),
        "native": compare(p, d, base, new),
        "native_secondary_band": compare(p, second, base, new),
        "alternate_distance": metric(d - second),
        "max_abs_coefficient_drift": discrepancy,
    }


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("folder", type=Path)
    args = a.parse_args()
    folder = args.folder
    folder.mkdir(parents=True, exist_ok=False)
    results = []
    for f in sorted(DATA.glob("????.json")):
        r = replay(read(f.stem))
        results.append(r)
        d = r["native"]
        print(
            f"{f.stem}  {d['mapped']['n']} / {r['validation_total']}   {d['community']['median']:.4f} -> {d['mapped']['median']:.4f}   {d['wins']} lower residuals"
        )
    if len(results) != 10:
        raise ValueError("Expected all ten records")
    (folder / "scores.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    with (folder / "native.csv").open("x", encoding="utf8", newline="") as file:
        w = csv.writer(file)
        w.writerow(
            [
                "scan",
                "model",
                "accepted",
                "proposed",
                "median",
                "p95",
                "maximum",
                "rmse",
                "over_1",
                "over_2",
            ]
        )
        for row in results:
            for key in ["identity", "community", "mapped"]:
                m = row["native"][key]
                w.writerow(
                    [
                        row["scan"],
                        key,
                        m["n"],
                        row["validation_total"],
                        m["median"],
                        m["p95"],
                        m["maximum"],
                        m["rmse"],
                        m["over_1"],
                        m["over_2"],
                    ]
                )


if __name__ == "__main__":
    main()
