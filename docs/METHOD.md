# Method and limits

## From one CT to another

Each pair uses two approved reconstructions at the same native pitch. Coordinates refer to voxel centers. Public interfaces use XYZ. All stored array dimensions, landmark locations, shifts and model coefficients use ZYX. Each low-resolution voxel center with index i corresponds to native index 4i + 1.5. The lookup table uses timestamp pairs, so no direction inference depends on filenames.

The fixed scan is the original. The moving scan is the December release. A positive fitted Z component maps a point to a higher Z index in the moving array. Inverting this field simply by changing the sign would evaluate it at the wrong point.

## Calibration and controls

1. Work at pyramid level 2 of the lossless, quantization-1 VC-Delta3D arrays. Rank full 64³ chunks by stored size as a rough texture indicator. Keep joint candidates with at least 62,000 bytes per chunk on each side. For each Z block, choose up to sixteen positions using a seeded size-weighted farthest-point rule. The size jitter has seed 132184.
2. Subtract a smoothed component, downweight invalid boundaries, apply a taper, then estimate an integer translation with a partially whitened cross-spectrum. Center a common window within both blocks. Estimate fractional shifts by maximizing a weighted Fourier correlation with Newton steps. Frequency magnitudes above 0.375 cycles per voxel are excluded. Windows with a weak peak, insufficient curvature, low support or an implausibly large shift do not enter the fit.
3. Hold out alternating 256-voxel Z bands in both directions at the reduced resolution. For the production transform, fit on all accepted calibration landmarks. The more flexible model was selected using PHerc. 211 as development data. Keep that scroll separate when interpreting transfer to the other nine.
4. Select up to four native 64³ test blocks per height using seed 1873, well inside active coarse blocks of the original CT. Exclude the lateral calibration block at the same height and both neighboring heights. Every native block is centered in one of the two middle chunk slots on each lateral axis. This separates the validation sites from the calibration windows on the source grid. The two reconstructions are of the same acquisition. This check measures spatial transfer.
5. Use the published inverse affine only for approximate Z centering of the **test** windows and as a comparator. It is absent from the landmark fit. Measure a fresh translational peak inside a common 48³ window. Exclude windows with less than 70% nonzero signal on either side, peak score below 0.64 or minimum curvature below 0.065. A second band at 0.235 cycles per voxel uses the same coarse shift. Report the change as sensitivity to the peak estimator.
6. Compare predicted and observed displacement vectors by their Euclidean length in native voxels. Report median, 95th percentile, maxima and individual paired wins. The identity comparator uses equal voxel indices. Each scan has one row regardless of the result.

The PHerc. 211 pilot used integer peak search radii (18, 5, 5) and native shift gates (71, 19, 19). The other nine have larger possible Z shifts. Their radii were fixed at (24, 8, 8), with gates (95, 31, 31). The native test uses the same settings on all ten. The JSON inventories give the complete selections, including excluded positions, and every threshold needed to replay the actual measurements.

## Field parameterization

Let p be a point in the original volume. First multiply ZYX by (19416, 7948, 7948) divided elementwise by the native dimensions. Center on (9600, 3900, 3900) and divide by (8600, 3000, 3000). Write the normalized coordinates as z, y, x.

The feature vector contains 1, z, y, x, z², zy, zx, yx, y² and x². Append thirteen cubic B-spline values on the clipped normalized z coordinate, followed by the same values times y and times x. Eleven evenly spaced knots from −1 to +1 have fourfold end knots. The spline basis saturates at each end. The polynomial part still extrapolates.

The field solves an iteratively reweighted least-squares fit to the three displacement components in **native voxel units**. Each of 18 passes solves a ridge system with diagonal 0.12, except for the four affine terms at 1e−8. The initial weights are all one. Subsequent weights are 1 / sqrt(1 + (r / s)⁴), clipped below at 0.0001. The residual length is r and s is the larger of 0.16 or twice the median residual. See [refit.py](../examples/refit.py) for the implementation.

The forward point is p + displacement(p). To invert at q, initialize p at q, then iterate p = q − displacement(p) for up to twelve steps. Failure to converge is an error. Every batch also checks the opposite mapping. The mesh converter repeats that check **after** float32 quantization and requires an error no larger than 0.003 voxel. These arithmetic checks cannot establish that the transform follows the correct papyrus.

## Fine-detail comparison

[texture.py](../examples/texture.py) tests how well actual CT structures line up. The script takes a 40³ window from each accepted native validation block, evaluates each map at the center and six axial neighbors, and uses a first-order local approximation throughout the window. It resamples the moving CT trilinearly, subtracts a Gaussian blur with sigma 1.45 and discards a three-voxel boundary. A normalized dot product on the remaining 34³ voxels measures agreement. The public figure shows the middle-height accepted site below the upper third of each original scan, with ties broken by block coordinates. All sites, including those outside this figure, contribute to the numerical table.

## Limits

Dense high-texture areas are overrepresented. Masking and correlation thresholds favor places where the two images already share structure. An entire region can fail before it reaches the statistics. Neighboring trials may be correlated. The local correlation peak can be affected by reconstruction filtering, periodic layers and the approximate Z window center. The second-band and texture checks share the same data and are supplementary. Small differences may be within local measurement uncertainty. For high-accuracy use, inspect the raw data close to the intended region and compare the community affine as well.
