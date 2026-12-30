# Transferring real surfaces

Three published TIFXYZ grids are transferred to their companion reconstructions. The original image provides the reference. The affine baseline uses the [published transform by campbelltron1](https://github.com/ScrollPrize/villa/issues/3139). The final image uses Papyrus Pair. The two target panels share the same December XY section and zoom. Orange traces show intersections with the transferred surface.

The central panel of PHerc. 1447 is a useful stress test. Its surface grid moves approximately 35 voxels in Z. Look for the horizontal fibers and the curved features in the three upper panels. The differences are easier to measure than to see.

![PHerc. 1447 surface transfer and XY intersections](surfaces/1447.png)

## What changed

The two primary columns below measure Pearson correlation of the same fine detail on the two reconstructions. Each comparison uses five parallel planes sampled on a 640 by 640 grid, including the central grid shown above. The final columns give raw CT correlation before filtering. Higher is closer.

| PHerc. | Affine detail | Pair detail | Affine raw | Pair raw | Native CT bytes for replay |
|---|---:|---:|---:|---:|---:|
| [0211](surfaces/0211.json) | 0.94443 | 0.94807 | 0.96036 | 0.96015 | 47,352,137 |
| [1203](surfaces/1203.json) | 0.92919 | 0.93090 | 0.93283 | 0.93898 | 61,271,175 |
| [1447](surfaces/1447.json) | 0.81642 | 0.86979 | 0.93236 | 0.95684 | 55,332,101 |

The gain in detail is modest in the first two examples. Fine-detail correlation improved on all 15 individual planes. Raw correlation on 0211 fell by 0.00021. See the [per-depth results](surfaces/summary.json) for unrounded scores and intensity errors. These are descriptive comparisons of one patch on each existing mesh. Calibration landmarks can be nearby. Do not interpret them as tests of new unwrapping, sheet continuity outside the displayed area, or ink visibility.

![PHerc. 211 surface transfer and XY intersections](surfaces/0211.png)

![PHerc. 1203 surface transfer and XY intersections](surfaces/1203.png)

## Reproduce

Install the replay dependencies from [REPLAY.md](REPLAY.md). Use the same work directory for the two commands below. The first command downloads three public surfaces and converts them. The second retrieves 1,219 compressed CT blocks, up to 163,955,413 bytes before disk allocation and protocol overhead. To limit the download, pass the same four-digit scan ID in place of `all` to both commands.

```sh
python examples/demo.py work/surfaces --scan all --fetch
python examples/surface.py work/surfaces work/ct work/comparison --scan all --fetch
```

If you have already run the three-surface demo, use only the second command. Omit `--fetch` for offline replay with a populated cache and specify a new output folder. The program checks mesh and compressed block hashes, recalculates the transferred coordinates, compares numerical results to the supplied reference and writes one image and score file per scan. Font rasterization may vary.

## Sampling and display

* **Selection.** Use the first row-major grid vertex at greatest chessboard distance from holes and the padded boundary. Take 16 guide steps in each direction, leaving at least three guide steps of support. Each of these grids uses 20 native voxels per guide step. The square spans nominally 5.53 to 5.99 mm per side. The selection only uses the original validity mask.
* **Geometry.** Transfer the guide vertices before interpolation. Resample the XYZ grids using cubic splines and derive unit normals by finite differences. Sample CT by trilinear interpolation at offsets of −4, −2, 0, 2, 4 native voxels along each grid's own normal. No post-transfer surface fitting is performed.
* **Scores.** Compare raw samples and the difference between two Gaussian smoothings at 0.65 and 3 pixels in the surface plane. Compute correlations after concatenating all depths. Also retain separate depth correlations for fine detail. The five planes are strongly correlated.
* **Display.** The top row shows fine detail at zero depth. The bottom row uses a 384 by 256 native-voxel XY window. Each row shares the 0.8th to 99.2nd percentile intensity limits across its three images. Both December sections are centered on the rounded Pair center and use the same CT pixels. Only the overlays change. The original section uses the rounded source center. Correlations use the underlying floating-point data.

Data and derived figures from Vesuvius Challenge, CC BY-NC 4.0. See [credits](CREDITS.md), [mesh locations](../examples/meshes.json) and the wider [ten-scroll comparison](RESULTS.md).
