"""Direction guardrails and lossless handling of the index grid."""

import csv
import json

import numpy as np
import pytest
import tifffile

from papyrus_pair import transfer_csv, transfer_mesh, transform
from papyrus_pair.cli import main
from papyrus_pair.io import load_mesh

A = "20250521151220"
B = "20261223155235"


def surface(src, shift=8100):
    src.mkdir()
    y, x = np.mgrid[0:10, 0:17]
    grid = np.stack([3200 + x * 20, 4800 + y * 20, y + shift], -1).astype("<f4")
    grid[0] = -1
    grid[3, 6] = -1
    for i, c in enumerate("xyz"):
        tifffile.imwrite(src / (c + ".tif"), grid[..., i], metadata=None)
    meta = {
        "format": "tifxyz",
        "scale": [0.05, 0.05],
        "bbox": [[-1, -1, -1], [0, 0, 0]],
        "volume_id": A,
        "area": 7,
    }
    (src / "meta.json").write_text(json.dumps(meta))
    return grid


def test_surface(tmp_path):
    x, y, z = [tmp_path / c for c in "xyz"]
    old = surface(x)
    record = transfer_mesh(x, y, A, B)
    assert record["written"] == 152 and record["vertices"] == 152
    new, meta = load_mesh(y)
    valid = old[..., 0] >= 0
    assert np.all(new[~valid] == -1)
    assert "area" not in meta and meta["uuid"] == "y" and meta["scale"] == [0.05, 0.05]
    np.testing.assert_array_equal(old, load_mesh(x)[0])
    np.testing.assert_allclose(meta["bbox"], np.stack([new[valid].min(0), new[valid].max(0)]))
    np.testing.assert_allclose(new[valid], transform(old[valid], A, B), atol=0.002, rtol=0)
    with pytest.raises(ValueError, match="source|Source"):
        transfer_mesh(y, z, A, B)
    transfer_mesh(y, z, B, A)
    np.testing.assert_allclose(load_mesh(z)[0], old, atol=0.003, rtol=0)
    with pytest.raises(FileExistsError):
        transfer_mesh(x, y, A, B)
    with pytest.raises(ValueError):
        transfer_mesh(x, x / "inner", A, B)
    with pytest.raises(ValueError):
        transfer_mesh(x, tmp_path / "wrong", B, A)


def test_exclusion(tmp_path):
    a = tmp_path / "a"
    b = tmp_path / "b"
    old = surface(a)
    old[1, :, 2] = 3
    tifffile.imwrite(a / "z.tif", old[..., 2])
    with pytest.raises(ValueError):
        transfer_mesh(a, b, A, B)
    assert not b.exists()
    info = transfer_mesh(a, b, A, B, drop=True)
    assert info["outside_target"] == 17 and info["written"] == 135
    assert np.all(load_mesh(b)[0][1] == -1.0)


@pytest.mark.parametrize(
    "defect", ["nan", "sentinel", "invalid", "negative_scale", "shape", "dtype", "empty"]
)
def test_failed_mesh_leaves_nothing(tmp_path, defect):
    a = tmp_path / "a"
    b = tmp_path / "b"
    old = surface(a)
    x = old[..., 0].copy()
    if defect == "nan":
        x[4, 2] = np.nan
    if defect == "sentinel":
        x[0, 0] = 300
    if defect == "invalid":
        x[2, 2] = -1
    if defect == "shape":
        x = x[:-1]
    if defect == "dtype":
        x = x.astype("f8")
    if defect == "negative_scale":
        (a / "meta.json").write_text(json.dumps({"scale": [1, -1], "format": "tifxyz"}))
    if defect == "empty":
        x[:] = -1
        for k in "yz":
            tifffile.imwrite(a / (k + ".tif"), x)
    tifffile.imwrite(a / "x.tif", x)
    with pytest.raises(ValueError):
        transfer_mesh(a, b, A, B)
    assert not b.exists()


def test_csv(tmp_path):
    src = tmp_path / "src.csv"
    dst = tmp_path / "dst.csv"
    src.write_text('tag,z,x,y,note\nP1,8500,2400,4350,"position, marked"\n', encoding="utf8")
    r = transfer_csv(src, dst, A, B)
    assert r["vertices"] == 1
    with dst.open(encoding="utf8", newline="") as f:
        result = list(csv.DictReader(f))
    assert result[0]["note"] == "position, marked" and result[0]["tag"] == "P1"
    p = transform([2400, 4350, 8500], A, B)
    np.testing.assert_allclose([float(result[0][k]) for k in "xyz"], p)
    with pytest.raises(FileExistsError):
        transfer_csv(src, dst, A, B)


@pytest.mark.parametrize(
    "text",
    [
        "",
        "x,y,z\n",
        "x,x,y,z\n1,2,3,4",
        "x,y,v\n8,9,10",
        "x,y,z\n1,2",
        "x,y,z\n1,2,nan",
        "x,y,z\n1,2,-1",
    ],
)
def test_reject_bad_csv(tmp_path, text):
    src = tmp_path / "src.csv"
    dst = tmp_path / "dst.csv"
    src.write_text(text)
    with pytest.raises(ValueError):
        transfer_csv(src, dst, A, B)
    assert not dst.exists()


def test_cli(tmp_path, capsys):
    assert main(["list"]) == 0
    assert A in capsys.readouterr().out
    src = tmp_path / "x"
    dst = tmp_path / "y"
    surface(src)
    assert main(["mesh", A, B, str(src), str(dst)]) == 0
    assert json.loads(capsys.readouterr().out)["written"] == 152
    with pytest.raises(SystemExit) as exc:
        main(["mesh", A, B, str(src), str(dst)])
    assert exc.value.code == 2
