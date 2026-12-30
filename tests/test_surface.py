"""Test reading sparse blocks against independent 3D interpolation."""

from __future__ import annotations

import sys
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.ndimage import map_coordinates


def example():
    folder = Path(__file__).resolve().parents[1] / "examples"
    spec = spec_from_file_location("pair_surface_example", folder / "surface.py")
    mod = module_from_spec(spec)
    with patch.object(sys, "path", [str(folder), *sys.path]):
        spec.loader.exec_module(mod)
    return mod


def test_interpolation_on_block_edges():
    mod = example()
    rng = np.random.default_rng(27189)
    a = rng.integers(0, 256, (128, 320, 448), dtype=np.uint8)
    v = rng.random((13, 14, 3), dtype="f") + np.array([191, 127, 63], "f")
    n = np.zeros_like(v)
    n[..., 2] = 1.0
    sheet = (v, n, np.array([192, 128, 64]))
    keys = mod.needed([sheet])
    seen = []

    def loader(row):
        z, y, x = [64 * i for i in row[0]]
        seen.append(row[0])
        return a[z : z + 64, y : y + 64, x : x + 64]

    out = mod.fetch_stack([sheet], loader, [[k] for k in keys])[0]
    assert len(keys) == 39 and seen == keys
    for key, xyz in mod.inputs(sheet):
        pts = np.moveaxis(xyz[..., ::-1], 2, 0)
        test = map_coordinates(a, pts, order=1, output="f")
        np.testing.assert_allclose(test, out[key], rtol=0, atol=6e-5)


def test_overlay_uses_correct_xy_frame():
    mod = example()
    y, x = np.indices((36, 44), dtype="f")
    a = np.stack((x + 200, y + 150, y * 0.5 + 330.25), -1)
    lines = mod.contour((a, None, np.array([222, 168, 340])))
    np.testing.assert_allclose(lines[..., 1], 129.5)
    np.testing.assert_allclose(lines[..., 0].min(), 170)
    np.testing.assert_allclose(lines[..., 0].max(), 213)
    np.testing.assert_allclose(np.linalg.norm(np.diff(lines, axis=1), axis=-1).sum(), 43)
