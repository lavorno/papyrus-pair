# Papyrus Pair

Move an existing surface or XYZ table between the original and December reconstructions of the same Herculaneum scroll. The two volumes have the same nominal voxel spacing, but their coordinates can differ by dozens of native voxels. A misplaced surface can follow an entirely different layer.

The ten pairs are the [Vesuvius Challenge volumes with a second approved reconstruction](https://scrollprize.org/prizes#2027-grand-prize). The converter runs offline on CPU. No scan, weights, GPU or remote service is required for conversion. The software fits a smooth displacement field from CT only. It never snaps a point to a nearby bright structure.

[Results by scroll](docs/RESULTS.md) · [Three surface comparisons](docs/SURFACES.md) · [Registration and limitations](docs/METHOD.md) · [Reproduction](docs/REPLAY.md) · [Credits and data terms](docs/CREDITS.md)

Across 2,565 usable native CT blocks, the new field reduced alignment error at 1,848 sites compared with the published affine. Median error decreased on eight of ten scrolls. PHerc. 268 and 1218 each had a slightly worse median. On three existing surfaces, fine-detail correlation with the original improved on every tested depth plane. These surfaces come from the public data browser. No ink is inferred.

![PHerc. 1447 across two reconstructions. The bottom row shows CT sections with the surface intersection in orange.](docs/surfaces/1447.png)

## Try a published surface

Use Python 3.11 or newer in an isolated environment. These commands run from the source tree. The last command explicitly downloads four files from the official open-data bucket. The PHerc. 211 example is about 310 kB. Use an unused directory.

```sh
python -m pip install .
papyrus-pair list
python examples/demo.py work/demo --fetch
```

This takes the released PHerc. 211 segment `20261028201525-crop1711-lines123-v9` from `20250821151803` to `20261223201402`, then maps it back. Inspect `work/demo/0211/paired.tifxyz` in the **December** volume. The two output grids keep the original rows, columns and holes. A good return trip tests the arithmetic and TIFF precision. Only an independent comparison with the actual scan can test the placement.

## Use your own data

Supply the **source volume timestamp first**, then its paired target. Both directions are supported. A coordinate file without a volume field cannot identify its source reliably. Check the source manually before conversion.

```sh
papyrus-pair mesh 20250821151803 20261223201402 my-surface.tifxyz work/december.tifxyz
papyrus-pair mesh 20261223201402 20250821151803 work/december.tifxyz work/returned.tifxyz
papyrus-pair points 20250821151803 20261223201402 landmarks.csv work/paired.csv
```

* A TIFXYZ directory must have `meta.json`, `x.tif`, `y.tif` and `z.tif`. Each channel is a single 2D float32 image. Holes must be exactly (−1, −1, −1). Malformed or partly missing coordinates stop conversion.
* The new surface has a new identifier, a recalculated bounding box, the same nominal grid scale and a `transfer.json` receipt. The tool omits old area estimates, derived normals, renders, sidecars and annotations that could be stale. Regenerate these on the target volume. It does not install or edit anything in a volume package.
* Default behavior rejects a source or result outside the matching range of voxel centers. For a **mesh**, `--drop-outside` explicitly allows points that leave the target to become holes. Check the count in the receipt. Source bounds are always checked.
* Point tables are UTF-8 CSV with unique headers including `x,y,z`. They may include extra columns. Their other field values pass through without modification. Coordinates are native voxel centers in XYZ order. Convert physical units, lower pyramid levels and crop offsets before using this tool.
* Outputs must use new paths. The command prints a JSON record. `beyond_z` and `beyond_box` count positions outside the axis-aligned bounds of the fitted landmarks in the original frame. Positions inside those bounds can still be far from calibration samples.

```python
from papyrus_pair import transform

points = [[3500.5, 4812.25, 8257.0]]
mapped = transform(points, "20250821151803", "20261223201402")
```

## Check the result before using it

Open the new TIFXYZ in a VC3D workspace for the exact destination volume. Compare XY intersections at both ends and in the middle. Check that the same folds, breaks and dense inclusions line up. Inspect the fibers on a fresh surface render and compare the neighborhood at normal offsets on both sides. Keep questionable segments separate. Revisit the source coordinate frame if many points are out of range.

The published [registration work by campbelltron1](https://github.com/ScrollPrize/villa/issues/3139) supplies the affine baseline. Papyrus Pair uses its own CT measurements for the fit. A smooth local field has more freedom and can perform worse in particular regions. See the complete comparisons and the cases where the baseline wins. Neither approach certifies winding identity or the presence of ink.

This tool transfers geometry only. It must not be used to import training information into a held-out area of another reconstruction. The two reconstructions share the same physical material. This is a separate geometry utility and has no role in crop-only ink inference.

## Reproduce or contribute

```sh
python -m pip install -c constraints-tested.txt ".[test]"
python -m pytest -q
python examples/refit.py work/numbers
```

The refit uses the included numerical landmarks. [Replay instructions](docs/REPLAY.md) cover optional downloads, a numerical comparison against native CT and the full measurement inventory. Software is MIT. Data, numerical derivatives and images have [separate terms and credits](docs/CREDITS.md).
