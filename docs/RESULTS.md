# Native registration results

Across ten scrolls the warp gave a lower displacement residual in **1,848 of 2,565 accepted blocks**. Median residual decreased on 8 of ten scrolls and the 95th percentile decreased on 10 of ten. There were 316 errors over one voxel using the published affine and 217 using the local field. These counts weight individual accepted blocks equally, so scrolls with more accepted windows contribute more.

The frozen test proposed 2,698 locations. Of those, 133 did not pass the signal, correlation or curvature gates. The table gives the full distribution by scroll. Units are **native voxels**. These are differences from local CT correlation peaks. No manually verified sheet correspondence or ink labels enter this test.

## Native residuals

The published affine comes from [campbelltron1](https://github.com/ScrollPrize/villa/issues/3139). Both transforms are measured here in the original-to-December direction on the same accepted blocks. The sites differ from the original affine report. PHerc. 211 was used during method development.

| Scroll | Usable / proposed | No transform, median | Affine, median | Pair, median | Affine, p95 | Pair, p95 | Pair wins |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0125 | 300 / 300 | 29.2700 | 0.3766 | 0.2143 | 0.9917 | 0.6489 | 244 |
| 0191 | 260 / 268 | 28.0941 | 0.3752 | 0.2688 | 0.7914 | 0.7477 | 179 |
| 0211 | 268 / 276 | 28.3738 | 0.4722 | 0.2326 | 0.9063 | 0.5799 | 238 |
| 0257 | 258 / 260 | 26.7519 | 0.3426 | 0.1708 | 0.8041 | 0.4290 | 214 |
| 0268 | 160 / 208 | 21.3374 | 0.9682 | 0.9947 | 1.5086 | 1.4998 | 80 |
| 0358 | 190 / 204 | 15.9320 | 0.6376 | 0.3269 | 1.6010 | 0.8204 | 161 |
| 0813 | 236 / 240 | 22.7627 | 0.1947 | 0.1685 | 0.4323 | 0.3747 | 131 |
| 1203 | 268 / 270 | 24.5328 | 0.2947 | 0.1803 | 0.7744 | 0.4305 | 232 |
| 1218 | 306 / 332 | 35.2326 | 0.8060 | 0.8101 | 1.3038 | 1.1933 | 179 |
| 1447 | 319 / 340 | 37.0423 | 0.7308 | 0.7037 | 1.4290 | 1.1668 | 190 |

### Exceptions

The following scrolls had at least one worse result with the local field among the three listed statistics. PHerc. 0191 (maximum), PHerc. 0268 (median), PHerc. 1218 (median, maximum). Reported wins count individual sites strictly below the affine residual. An improvement on a majority of blocks can coexist with a worse median or maximum.

## Fine-detail agreement

A second comparison resampled actual image neighborhoods in both coordinate systems. The mean correlation of high-pass texture improved on 10 of the ten scans and the local field gave higher correlation on 1,722 of 2,565 individual windows. Higher values indicate closer alignment. The comparison uses the same data as the displacement test.

| Scroll | Affine mean | Pair mean | Pair wins | Blocks |
|---|---:|---:|---:|---:|
| 0125 | 0.86423 | 0.91154 | 244 | 300 |
| 0191 | 0.89286 | 0.91258 | 172 | 260 |
| 0211 | 0.85792 | 0.92347 | 222 | 268 |
| 0257 | 0.88123 | 0.91012 | 201 | 258 |
| 0268 | 0.62788 | 0.63640 | 76 | 160 |
| 0358 | 0.78083 | 0.84934 | 141 | 190 |
| 0813 | 0.91359 | 0.91653 | 109 | 236 |
| 1203 | 0.91042 | 0.93379 | 205 | 268 |
| 1218 | 0.76273 | 0.77156 | 174 | 306 |
| 1447 | 0.79817 | 0.80922 | 178 | 319 |

The figure shows one middle-height window for each scroll among the accepted non-reserved positions. A deterministic ordering selects the examples without inspecting residuals. They include regressions. The two numerical values per row are the local 3D correlations before and after applying the nonlinear field in place of the published affine.

![Original and resampled CT sections and absolute residuals at ten predefined native test sites](texture.png)

## Released surface round trips

The [actual CT comparisons](SURFACES.md) show fiber detail and XY intersections at one automatically selected location per surface.

The example fetches three published grids, moves each to the December reconstruction, writes float32 channels, then maps back. All valid indices and holes are preserved in these cases. The last column measures serialization and inverse precision. It does not estimate physical registration accuracy.

| PHerc. | Valid vertices | Maximum round-trip error, voxels |
|---|---:|---:|
| 0211 | 22,420 | 0.0004883 |
| 1203 | 11,100 | 0.0002441 |
| 1447 | 72,034 | 0.0004883 |

## Files and replay

The [offline report](scores.json) includes the alternating-height refit, a second frequency band on validation data, and distribution summaries. See also [native.csv](native.csv), [the full texture assessment](texture.json), [surface conversion records](roundtrips.json) and the [method](METHOD.md). Full measurement replay can require 5,388,833,298 compressed bytes across 29,720 distinct CT payloads, before protocol and file-system overhead. The [reproduction instructions](REPLAY.md) start with a smaller check.

| Scroll | Native pitch | Affine source | Pinned locations and ranges |
|---|---:|---|---|
| 0125 | 9.362 µm | [Matrix](https://github.com/campbelltron1/villa/blob/2c0d964e8919718f4cad0d76d32ce554c2900ac2/transforms-20261223/PHerc0125/20261223220532-to-20250821151825-r1/fit/transform.json) | [Measurements](pairs/0125.json) |
| 0191 | 9.362 µm | [Matrix](https://github.com/campbelltron1/villa/blob/2c0d964e8919718f4cad0d76d32ce554c2900ac2/transforms-20261223/PHerc0191/20261223220531-to-20250821151635-r1/fit/transform.json) | [Measurements](pairs/0191.json) |
| 0211 | 9.362 µm | [Matrix](https://github.com/campbelltron1/villa/blob/2c0d964e8919718f4cad0d76d32ce554c2900ac2/transforms-20261223/PHerc0211/20261223201402-to-20250821151803-r1/fit/transform.json) | [Measurements](pairs/0211.json) |
| 0257 | 9.362 µm | [Matrix](https://github.com/campbelltron1/villa/blob/2c0d964e8919718f4cad0d76d32ce554c2900ac2/transforms-20261223/PHerc0257/20261223202814-to-20250821151750-r1/fit/transform.json) | [Measurements](pairs/0257.json) |
| 0268 | 8.640 µm | [Matrix](https://github.com/campbelltron1/villa/blob/2c0d964e8919718f4cad0d76d32ce554c2900ac2/transforms-20261223/PHerc0268/20261223214137-to-20251110183117-r1/fit/transform.json) | [Measurements](pairs/0268.json) |
| 0358 | 9.362 µm | [Matrix](https://github.com/campbelltron1/villa/blob/2c0d964e8919718f4cad0d76d32ce554c2900ac2/transforms-20261223/PHerc0358/20261223203033-to-20250821151737-r1/fit/transform.json) | [Measurements](pairs/0358.json) |
| 0813 | 9.362 µm | [Matrix](https://github.com/campbelltron1/villa/blob/2c0d964e8919718f4cad0d76d32ce554c2900ac2/transforms-20261223/PHerc0813/20261223203449-to-20250821151723-r1/fit/transform.json) | [Measurements](pairs/0813.json) |
| 1203 | 9.362 µm | [Matrix](https://github.com/campbelltron1/villa/blob/2c0d964e8919718f4cad0d76d32ce554c2900ac2/transforms-20261223/PHerc1203/20261223201356-to-20250820131727-r1/fit/transform.json) | [Measurements](pairs/1203.json) |
| 1218 | 8.640 µm | [Matrix](https://github.com/campbelltron1/villa/blob/2c0d964e8919718f4cad0d76d32ce554c2900ac2/transforms-20261223/PHerc1218/20261223210333-to-20250521120456-r1/fit/transform.json) | [Measurements](pairs/1218.json) |
| 1447 | 8.640 µm | [Matrix](https://github.com/campbelltron1/villa/blob/2c0d964e8919718f4cad0d76d32ce554c2900ac2/transforms-20261223/PHerc1447/20261223155235-to-20250521151220-r1/fit/transform.json) | [Measurements](pairs/1447.json) |

See [data credits and terms](CREDITS.md). The examples are technical CT comparisons. No unpublished text is shown or claimed.
