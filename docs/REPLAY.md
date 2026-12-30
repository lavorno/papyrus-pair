# Reproducing the measurements

Use the repository checkout for examples and tables. The installed converter ships only its Python modules and fitted parameters. Run commands from the repository root with a fresh work directory for each set of outputs. `constraints-tested.txt` records the tested Windows CPython 3.12.8 stack. Different linear algebra libraries can change low-order digits.

## Offline refit

```sh
python -m pip install -c constraints-tested.txt ".[test]"
python -m pytest -q
python examples/refit.py work/refit
```

The tests exercise both directions, point batches, the local Jacobian on interior probes, CSV fields, TIFXYZ scale and holes, end boundaries, malformed inputs and safe failure on existing outputs. This stage requires no CT. The refit uses all selected landmarks in `docs/pairs/NNNN.json`. It verifies the point split and a reproducible numerical fit for each of the ten transforms. The numerical report is `work/refit/scores.json` with a compact `native.csv`. Compare them with the archived [scores](scores.json) and [table](native.csv).

Each JSON inventory records both source paths, every fixed chunk position, compressed block ranges, sizes, checksums, fit or validation status and measured translations. Positions are **ZYX** within these inventories. The public CLI always expects **XYZ**. A null block refers to Zarr fill. The selection itself is frozen for replay. This avoids reselecting sites based on the result or on the current object listing. The selection method and seeds are in [METHOD.md](METHOD.md).

## Independent surface conversion

```sh
python examples/demo.py work/surfaces --scan all --fetch
```

The three [source meshes](../examples/meshes.json) are retrieved from the official bucket. Inputs are checked against sizes and SHA-256 before conversion. The source grids, returned surfaces and measured inverse errors stay local. In offline mode omit `--fetch` and put the four pinned inputs under `work/surfaces/NNNN/input.tifxyz/` first. Use the numeric volume ID in the receipt to select the destination volume in VC3D.

## Replay peak measurements

For a direct comparison of the converted surfaces on the companion CT, see the [surface example](SURFACES.md).

```sh
python -m pip install -c constraints-tested.txt ".[replay]"
python examples/replay.py 0211 work/ct --fetch
python examples/replay.py 0211 work/ct
```

The first invocation explicitly downloads one calibration location and one validation location. The second checks and reuses the cache offline. The reader accepts only the pinned public host and byte ranges. Each compressed block is checked by SHA-256 before decoding. A changed input or classification ends replay. Use `--index 1` to inspect the second record at both resolutions. Run the following for one complete scroll, or substitute any other four-digit ID from the table.

```sh
python examples/replay.py 0211 work/ct --all --fetch
```

The reference selection includes exclusions. Many thousands of small byte ranges are involved in a full ten-scroll replay. Check the transfer budget in [RESULTS.md](RESULTS.md) first. The cache holds separate compressed blocks. Actual disk use depends on allocation-unit size. A local SSD with small allocation units is preferable. Use one writer per cache.

## Native image comparison

```sh
python examples/texture.py work/ct work/gallery --fetch
```

This replays the single preselected site per scroll used in [the figure](texture.png). Use `--all` with an unused output folder to obtain [the full numerical table](texture.json). It processes every accepted validation block, then uses the same ten preselected sites for the illustration. The numbers are independent of the display scaling. The three intensity panels share a fixed standard-deviation scale and the two absolute residual panels share another. Every panel is a nearest-neighbor enlargement of a 34-pixel crop. Font rendering may vary by Pillow version.

```sh
python examples/texture.py work/ct work/texture-full --fetch --all
```

The full replay uses the same cache as peak measurement. Offline mode is the default for all example scripts. The experiments do not require a GPU, credentials, screen annotations, ink labels or private contest discoveries.
