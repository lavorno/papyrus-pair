"""Geometry and direction invariants on the packaged models."""

import numpy as np
import pytest

from papyrus_pair import list_scans, transform
from papyrus_pair.mapping import displacement, lookup, mapped

PAIRS = list(list_scans())


def test_distinct_metadata():
    numbers = [str(r[k]) for r in PAIRS for k in ("original", "december")]
    assert all(len(s) == 14 and s.isdecimal() for s in numbers)
    assert len(set(numbers)) == 2 * len(PAIRS)
    assert len({r["scroll"] for r in PAIRS}) == len(PAIRS)
    assert all(r["um"] in (8.64, 9.362) for r in PAIRS)


@pytest.mark.parametrize("r", PAIRS, ids=[r["scroll"] for r in PAIRS])
def test_round_trip_and_local_jacobian(r):
    a, b = r["original"], r["december"]
    model, back = lookup(a, b)
    assert not back and lookup(b, a)[1]
    box = np.asarray(r["source_shape"])[::-1]
    p = np.random.default_rng(9210).uniform(180, box - 180, (100, 32, 3))
    x = transform(p, a, b)
    np.testing.assert_allclose(
        x - p, displacement(p.reshape(-1, 3)[:, ::-1], model)[:, ::-1].reshape(p.shape), atol=1e-10
    )
    np.testing.assert_allclose(transform(x, b, a), p, rtol=0, atol=1e-6)
    jac = np.stack([transform(p + v, a, b) - x for v in np.eye(3)], -1)
    assert np.all(np.linalg.det(jac) > 0.95)
    assert np.max(np.linalg.norm(jac - np.eye(3), axis=(-1, -2))) < 0.05
    assert transform(p[2, 1], a, b).shape == (3,)


def test_timestamps():
    with pytest.raises(ValueError):
        lookup("0211", "1447")
    with pytest.raises(ValueError):
        lookup(PAIRS[0]["original"], PAIRS[1]["december"])
    with pytest.raises(ValueError):
        lookup(PAIRS[0]["original"], PAIRS[0]["original"])


@pytest.mark.parametrize(
    "p",
    [
        1.0,
        [1, 2],
        ["a", "b", "c"],
        [0.0, np.nan, 0.0],
        [-1.0, 10.0, 10.0],
        [2e6, 100, 100],
        [0, 0, np.inf],
    ],
)
def test_bad_points(p):
    with pytest.raises(ValueError):
        transform(p, PAIRS[0]["original"], PAIRS[0]["december"])


def test_batch_boundary():
    a = PAIRS[0]["original"]
    b = PAIRS[0]["december"]
    points = np.tile(np.array([3450, 3100, 2000]), (33003, 1))
    out = transform(points, a, b)
    assert np.max(np.ptp(out, axis=0)) < 1.0e-10
    assert transform(np.empty((0, 3)), a, b).shape == (0, 3)


def test_target_boundary():
    model, back = lookup("20250521151220", "20261223155235")
    with pytest.raises(ValueError, match="target"):
        mapped([[3311.0, 3522.0, 4.0]], model, back)
    q, r = mapped([[3311.0, 3522.0, 4.0]], model, back, allow_outside=True)
    assert q[0, 2] < 0 and r["outside_target"] == 1 and r["beyond_z"] == 1
