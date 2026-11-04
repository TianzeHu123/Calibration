# Algorithms and limits

[Home](../README.md) · [中文](../README.zh-CN.md) · [User guide](USER_GUIDE.md)

## 1. Forward map and inverse compensation

Let `c` be the writing command coordinates and `q` the readback coordinates under a fixed protocol. Calibration estimates:

```text
q = F(c)
new command c* = inverse(F)(desired readback q*)
```

For an affine model, `q = A c + b` and compensation is `c* = inverse(A) (q* - b)`. The model describes the combined effects of the writing and readback chains under a fixed protocol. These images alone cannot separate the two sources of error or independently identify physical writing error or an absolute length scale.

The GUI coordinate mapping converts input XML coordinates to image pixels. Compensation is calculated in the pixel model, then mapped back to XML units. A shared 512×512 canvas does not mean 512 nm.

## 2. Image evidence

- [Loading](../stm_image_io.py): native channels, metadata and valid-pixel masks; regular color images are processed as luminance.
- [Processing](../stm_calib_processing.py): background correction and scar repair on a working copy, with the raw data retained; repaired locations are excluded from the valid region for detection.
- [Binary detection](../stm_binary.py): threshold, polarity, region area and centroid calculation.
- [Fusion detection](../stm_auto_detection.py): connected components at multiple thresholds and multiscale LoG, with checks for local contrast, curvature, valid neighborhoods, stability and merged spots.

Fusion candidates come from the image itself. Observed coordinates are not moved toward a fitted grid, and missing sites are not fabricated as observations. Orange review-only candidates are excluded from matching, and method support counts are not interpreted as confidence probabilities. Repaired pixels are not recovered measurements.

The Gwyddion plane/scar steps call a local native library. Row-wise polynomial correction is a NumPy port with documented provenance. See the [Gwyddion notes](../stm_workbench/third_party/gwyddion/README.md) for algorithm versions, defaults and licensing.

## 3. Matching and robust fitting

[stm_calibration.py](../stm_calibration.py) and [stm_nonlinear.py](../stm_nonlinear.py) perform the following steps:

1. Constrain translation using the planned center and the manually selected readback center.
2. Construct initial estimates from centers, scales or array structure.
3. Perform one-to-one assignment while allowing unmatched points, preventing one observation from being assigned to several planned points.
4. Estimate deformation through RANSAC / robust fitting and iterative assignment.
5. Check the result against the final inlier threshold, reliable-match fraction and spatial coverage.

The GUI requires reliable correspondences for at least 40% of planned points by default. Periodic arrays can still be mismatched by a full period. Some array initializations use a near-identity affine prior and cannot guarantee recovery from arbitrary large rotations, severe deformation or an incorrect center.

The 40% criterion is matching coverage, not fabrication yield. Periodic identity is not guaranteed by a small residual.

## 4. Model selection

| Mode | Two-dimensional changes it can describe |
| --- | --- |
| Translation | Global XY translation |
| Axis scale | Translation and independent X / Y scaling; not general rotation or shear |
| Similarity | Translation, rotation and uniform scaling |
| Affine | Translation, rotation, anisotropic scaling and shear |
| Quadratic | Affine terms plus regularized two-dimensional quadratic terms, including XY cross terms |
| Auto | Compares the spatial holdout performance of affine and regularized quadratic models |

Auto mode does not search all candidate model families. A quadratic model requires enough points, adequate spatial coverage and a clear improvement in spatial holdout results; a smaller training residual alone is insufficient. A manually selected quadratic model also blocks export if it fails validation.

Spatial holdout validation is conditional on the current correspondences. It is not a substitute for an independent physical write/read.

## 5. New targets and export checks

[set_export_targets](../stm_nonlinear.py) retains the original calibration and recalculates inverse solutions for new targets. [PicoLITH I/O](../stm_picolith.py) supports Point / RectArray; export expands all targets into individual Point elements. It preserves the order of explicit Points, the order obtained by expanding RectArray with the selected anchor and Row axis, and the associated color and operation parameters. The software's RectArray expansion convention still needs to be checked against the instrument's actual execution order.

[Target scaling](../stm_target_scaling.py) uses the original target `p`, its bounding-box center `c` and scale factor `s`:

```text
scaled_target = c + s * (p - c)
command = inverse(F)(scaled_target)
```

It therefore does not directly shrink already compensated commands. Auto shrink searches for a large scale factor that passes the checks, without guaranteeing the global maximum. If the center is unreachable, there may be no solution.

Export checks cover finite values, duplicate points, bounds, collisions after rounding, forward substitution, model validity and spatial support constraints where applicable. Passing these checks only means the software model permits export.

Export is validated again after integer quantization. Coordinates are not silently clipped to the canvas boundary.

## 6. Capability boundaries

| Problem | Current capability | Evidence or implementation still required |
| --- | --- | --- |
| Stable two-dimensional translation, scaling and shear | Fitting and inverse compensation | Subsequent independent writing validation |
| Smooth local two-dimensional curvature | Quadratic model constrained by validation and coverage | Dense, reliable measurements; arbitrary local fields / TPS are not implemented |
| Some writing points fail | Allows missing points and retains unmatched points | A coordinate model cannot guarantee successful writing or repair an already damaged sample |
| Ambiguous identities in periodic arrays | Manual center selection, numbering and correspondence diagnostics | Asymmetric markers or additional identity references |
| Thermal drift | Multiframe registration and time-trend diagnostics | Online observations, a time-dependent model and a controller interface |
| Creep and hysteresis | Generates local pre-motion paths to help standardize the motion history | Parameter calibration and a real-time inverse model; non-writing behavior at low bias and effectiveness remain unverified |
| Absolute nm accuracy | Can use an explicit external dimension conversion | An independent physical scale, separation of write/read errors and instrument metrology |
| Transfer between instruments or protocols | The software method can be reused | New calibration data from the target instrument; applicability of an old model cannot be promised |

These are software capabilities and known limits. No hardware accuracy, quantitative creep improvement, or cross-instrument transfer has been established.

## 7. Reproducibility

When comparing algorithms, keep the raw image, channel, processing, center and tolerance fixed. Report candidate counts, the reliable-match fraction, fit error and rejection reasons. Do not report only the best residual from repeated attempts.

In the previous example, fusion mode did not reach the acceptance threshold, while binary mode passed after the tolerance was manually increased to 4 px. This illustrates why the degree of automation and actual detection performance must be evaluated separately. See the [bilingual quickstart](Quickstart.zh-en.txt) for the historical settings and [VALIDATION.md](VALIDATION.md) for the scope of testing.
