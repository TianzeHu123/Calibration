# User guide

[Home](../README.md) · [中文](../README.zh-CN.md) · [Installation](INSTALLATION.md) · [Algorithms](ALGORITHMS.md)

## Prepare the inputs

Calibration requires two corresponding inputs: **the PicoLITH XML actually executed for this run** and **the STM readback image acquired afterward**. A reference image is optional. Readback inputs can be MI / GWY / GSF files or regular images; a production target can be imported separately after fitting.

MI support currently covers two-dimensional Image data in `BINARY` / `BINARY_32` format, not ASCII MI or spectroscopy. MI import reverses rows but not columns; `scanUp` is retained as metadata without applying another flip. Check the readback orientation to avoid manually flipping an already normalized image again.

Keep the original files and record the scan range, channel, trace/retrace direction, read/write bias, speed, dwell time, feedback and pre-motion settings. Use the same conditions when applying the model later.

The default is a shared 512×512 canvas: XML X / Y coordinates run from 0–511, with X increasing to the right and Y downward. Other pixel resolutions map to the same canvas, so no manual nm dimensions are required. Advanced nm mode requires trustworthy dimensions and coordinate conversions; image pixels alone do not establish physical lengths.

## 1. Import and process

1. Open **01 Input** and select the STM file and the calibration XML actually written.
2. Check the data channel. Automatic selection prefers forward height/topography and does not select Current by default. Select `Current (Trace)` or the corresponding channel name manually if needed.
3. If the input is a screenshot with borders, a scale bar or a color bar, use **Select full scan region** to select the entire scan field. Do not select only a local part of the dot array: this changes the XML-to-image coordinate mapping. Use **Add exclusion** to exclude overlaid text or defects.
4. If the XML contains RectArray elements, check the anchor and Row axis in the advanced settings. The defaults are **First point / Rows along Y**, with rows as the outer expansion loop. This expansion convention has not been independently checked against the instrument's actual execution order; compare it with the PicoLITH preview.
5. Open **02 Processing** and select raw data, plane correction, plane plus row correction, or the full process.
6. When using the full process, inspect the original image, processed image and scar mask. Repaired pixels are not used as evidence for measured point centers.

The full process uses a default row-wise polynomial degree of 1. Scar defaults are a low threshold of 0.25, high threshold of 0.666, minimum length of 16 px and maximum width of 4 px. Processing corrects the background and scars without geometrically warping XY coordinates.

## 2. Detect points

Open **03 Detection**:

| Mode | How to use it |
| --- | --- |
| Bright peaks (original) | For distinct bright spots, first inspect the original peak-detection results |
| Binary centroids | Select bright/dark polarity, drag the threshold slider or enter a value, and adjust the minimum and maximum areas |
| Auto: multi-method fusion | Combines several thresholds and LoG scales; inspect both accepted and review-only candidates |

The binary threshold is normalized intensity on a **0–100** scale, not a physical current or height unit. The default threshold is 70 and the area range is 20–400 pixels. Area is a count of image pixels and therefore depends on image resolution.

In the automatic-detection view, cyan circles indicate support from multiple methods, green circles indicate stable detections from one method, and orange crosses are for review only: **they are excluded from matching**. A support count is not a probability. The software does not invent "observed points" to fill an ideal grid.

Check for split spots, merged neighboring spots and defects mistaken for spots. For Current images, binary centroids may work better than fusion; choose based on the image evidence.

## 3. Select the center manually and fit

1. Use the center-selection control and click **the corresponding center of the complete planned array** in the readback image.
2. Missing points are still part of the plan. Do not use the mean position of the surviving bright spots as the center of the complete array.
3. Keep the default **Auto: affine / validated quadratic**, or choose a simpler model appropriate to the error type.
4. Click **Fit**.

The GUI defaults are a matching search radius of 6 px and a final inlier tolerance of 1.8 px. At least 40% of planned points must have reliable matches. For 64 planned points, at least 26 reliable correspondences are required, along with model identifiability and adequate spatial coverage.

The search radius determines candidate correspondences; the inlier tolerance determines acceptance in the final fit. These are separate parameters. If the image is not 512×512, px here still means pixels in the analysis image.

## 4. Assess whether the fit is trustworthy

Inspect match numbers and connecting lines, especially at missing rows or columns and near the edges. A low residual can still result from matching the array one or more full periods away; selecting the center manually cannot completely rule this out. Asymmetric markers in later experiments can help establish point identities.

Inspect the model selection, inlier distribution, residuals and spatial holdout results. A quadratic model requires adequate spatial coverage and improved validation results. Export may still be blocked when a quadratic model is selected manually.

If the software reports too few inliers or excessive residuals, check the following in order:

1. Confirm that the calibration XML is the file actually executed for this run, and that the axes and channel are consistent.
2. Check that the selected center represents the complete array and is not shifted by one or more periods.
3. Check whether detection missed valid points, included background or merged several spots.
4. After confirming candidates and point numbers, decide whether manually adjusting the inlier tolerance is justified. The software does not relax it automatically.

In a previous diagnosis using a real image, a binary threshold of 70 and tolerance of 4 px produced 40/64 correspondences and a fit RMSE of approximately 2.4708 px; 1.8 px did not pass. **These settings are historical results for that example, not general recommendations or instrument accuracy measurements.**

Refit after changing the inputs, processing, detection parameters or center. Changing the language or theme only changes the display.

## 5. Import a production target and export

1. Keep the successful calibration fit and open **04 Pattern**.
2. Click **Import & compensate new pattern…**. Point / RectArray inputs are supported; their point count and arrangement may differ from the calibration array.
3. The new target coordinates represent the desired readback positions. The program inverts the existing model without refitting the calibration points.
4. Compare the desired target, compensated commands and model predictions; check the export status.
5. Click **Export XML…** and choose a new filename. The suggested default is `<target_name>_corrected.xml`; a corresponding `<target_name>_corrected.calibration.json` is saved alongside it.
6. Reopen the exported file in PicoLITH and check the point count, positions, point order, Colors / Operation and writing parameters.

To correct the original pattern instead, select **Use original pattern**. The JSON records the model, processing and checks for traceability. The current GUI has no implemented entry point for restoring a complete calibration session from a report; after restarting, import the inputs and fit again.

## 6. Handle targets outside the window

In **04 Pattern → Actual size / uniform scaling**, enter a percentage or click **Auto shrink to exportable range**. At 80%, the original target's width, height and spacing all become 80% of their original values before the inverse is recalculated. This changes the actual size of the writing target.

Scaling preserves the center of the target's bounding box, without automatic translation or clipping. If the center itself is unreachable, shrinking may have no solution; adjust the position in the target XML. Overlapping coordinates after rounding or insufficient spatial support also block export. See the [scaling guide](STM_点阵缩放_操作说明.md).

## 7. Optional drift measurement and pre-motion

- **Drift:** import multiple frames of the same region, enter the actual acquisition times and select a nonperiodic reference region if needed. Results are reported in px / px/s and are not automatically added to static coordinate compensation.
- **Pre-motion:** select the production XML you actually intend to execute, set a lower bias, X / Y / XY direction, peak-to-peak distance and cycle count, then generate a reciprocating path near the start point. Whether the lower bias avoids writing requires experimental verification.
- Pre-motion changes the motion history. Use the same pre-motion settings for calibration and production writing. It is not equivalent to real-time inverse creep compensation or hardware protection.

See the [drift and pre-motion guide](STM_漂移测量与起点预运动_操作说明.md) for the complete procedure.

## 8. Validate independently and save

After writing again, acquire a new raw image under the same read conditions. Independently calculate position errors, the missing-point fraction and their spatial distribution. Do not create agreement by warping the new image onto the target image.

Save the inputs, compensated XML, JSON report and actual instrument parameters. The current repository tests and GUI checks are software validation; see the [validation record](VALIDATION.md) for the status of instrument validation.
