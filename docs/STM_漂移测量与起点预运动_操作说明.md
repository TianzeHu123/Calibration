# STM Drift Measurement and Start Pre-motion

This version adds drift measurement and start pre-motion to the existing 2D lattice calibration and arbitrary new-pattern compensation. It reads local files and generates XML; it does not connect to or operate the STM.

Use `STM_Calib_PicoLITH_2D_Auto.exe` from the latest [release](https://github.com/TianzeHu123/Calibration/releases/latest). The integrated application includes the features described here. The single-file executable unpacks temporary resources in its launch directory and removes them on normal exit, so launch it from a writable folder. Building and verification used the project's separate Python environment; Blender Python was neither used nor modified.

[Home](../README.md) · [Complete workflow](USER_GUIDE.md)

## 1. Back-and-forth motion near the start point

This feature moves **back and forth near the production start point**; it does not traverse the entire production pattern in advance. Both distance and cycle count are configurable.

1. Open **Pre-motion** and select **the production XML you actually intend to execute**. Compensated XML exported after fitting is filled in here automatically. Distinguish the design-target XML from the actual compensated-command XML.
2. Enter the pre-motion Bias manually. If the first production point's Bias is `Specified`, the program reads it from the file. If it is `Unspecified`, enter the actual production start Bias as a reference. `Unspecified 0` does not mean 0 V.
3. Select X, Y, or XY. X/Y moves back and forth along one axis. XY runs X first, then Y; one round trip on each axis constitutes one cycle.
4. Enter the **peak-to-peak distance** and a positive integer cycle count. Peak-to-peak distance is the total span between the two endpoints: with center X=150 and distance=12, the X endpoints are 144 and 156. By default, units match the original XML's shared 0–511 canvas and are not automatically interpreted as nm.
5. Leave the nearby center blank to use the first production point, or enter `x,y`. Each cycle ends at the first production point. A center different from that point adds connecting segments, which are recorded in the report.
6. Click **Generate / preview pre-motion** and inspect the enlarged trajectory and messages. Use the mouse wheel or right-hand scrollbar to reach the buttons and results on this long page.
7. Export a standalone pre-motion file or, when eligible, use **Export pre-motion + write XML…**. Combined export also saves a standalone pre-motion XML and a JSON parameter record.
8. In PicoLITH, check colors, Bias, point order, and operation settings. Confirm on the instrument that low Bias is set before running. XML cannot guarantee protection during entry from an unknown tip position to the start point.

### Preserved settings and limits

- Pre-motion inherits Scan Speed, Pause Time, feedback, and other settings from the first production point's color recipe. It changes only the pre-motion Bias.
- Pre-motion Bias must have the same sign as production Bias and a strictly smaller absolute value. The program provides no “no-writing threshold.” Whether lower Bias leaves the sample unchanged requires independent validation.
- This motion includes no tip retraction, Z control, or collision protection. It is not a quantitative inverse creep model.
- Preserving speed and dwell settings does not make the actual motion frequency equal to that of an arbitrary production pattern. `Unspecified` parameters inherit the instrument's current state; movement and switching times have no measured guarantee.
- Combined export uses at most six color groups. It preferentially reuses an identical low-Bias recipe or a color slot not referenced by the production pattern. Production primitives and colors used by the production pattern remain unchanged.
- If the first production point's Bias is not explicitly specified, combining files would cause it to inherit the low Bias, so the program blocks combined export. After standalone pre-motion, restore production Bias on the instrument before executing the original production file.
- Out-of-bounds coordinates are not clipped. Fractional endpoints are not automatically rounded to alter the distance. The report states that PicoLITH support for fractional coordinates has not been verified.
- Regenerate the plan after the source file changes. An old plan cannot overwrite the input file.

**Pre-motion changes the motion history before production writing begins. Calibration writing and production writing should use the same pre-motion settings. After enabling or changing pre-motion, reassess whether the previous calibration still applies.** Do not assume that compensation results obtained without pre-motion carry over to the new conditions.

## 2. Drift measurement

1. Repeatedly scan the same region with the same channel and readback settings. Prepare at least two MI, GWY, GSF, or ordinary image frames. Use 3–5 frames to inspect trends.
2. Open **Drift** and click **Add images…**. Import frames in their actual acquisition order.
3. Select a consistent channel. Prefer Current Trace when available in MI files, while checking the channel name and scan direction.
4. Select each frame's table row, enter its relative acquisition time in seconds, and click **Record time**. The first frame can be 0; enter the actual elapsed times for the remaining frames. File creation and modification times are not used as acquisition times.
5. Optionally select a stable, nonperiodic reference region in the first frame. You can also click the same defect in each frame to provide a coarse displacement prior. Manual priors only resolve periodic ambiguity; they do not force a match.
6. Click **Measure drift**. Inspect the red/cyan overlay, XY displacement versus time, failure reasons, and constant-velocity checks.
7. Save the JSON report. Changing images, channel, times, reference region, or landmarks invalidates the previous result and requires a new measurement.

### Interpreting the results

- `observed_shift_xy` is the displacement of image features relative to the first frame, with X positive to the right and Y positive downward.
- `move_image_to_reference_shift_yx` is the alignment shift to apply to a later image. Its order is Y, X, and its sign is opposite to the observed displacement.
- Two frames estimate only the average velocity over that interval. With three or more frames, held-out-frame checks use the same first-frame reference. Successful registration does not mean constant-velocity prediction has passed.
- A velocity is not accepted as reliable when correlation is low, competing peaks are similar, or the peak touches the search boundary. If a periodic lattice has whole-period ambiguity, select a nonperiodic reference region or verify the coarse displacement prior.
- Invalid pixels are not filled in as measurements. Image-alignment interpolation is for display only and does not modify the original files.
- Results are in px and px/s and include the combined effects of read scanning, drift, creep, and contrast changes. They are not added directly to the original static compensation and do not establish absolute accuracy in nm.
- Native metadata checks cover only the channel, direction, sampling, and scan parameters that can be read. They cannot establish that the complete physical readback protocol was identical.

## 3. Recommended experimental sequence

First select the pre-motion distance, cycle count, and low Bias, and check in a separate region whether the motion changes the sample. Then, with fixed pre-motion and write/read settings, write a calibration lattice, acquire a native readback image, and fit the 2D mapping. Import a new target pattern, export compensated XML, and begin production writing with the same pre-motion settings. Validate the result using an independent native readback image.

Drift measurement diagnoses and compares the current state. This version does not directly subtract image displacement as a writing error. Per-point time compensation, calibration of multi-exponential creep parameters, and real-time controller updates still require verification of actual timing, motion history, and interfaces.

## 4. Implementation and validation

The core files `stm_drift.py`, `stm_preconditioning.py`, and `stm_motion_ui.py` include comments on signs, units, periodic ambiguity, low Bias, and timing limits. Existing static calibration and new-target inversion logic remain separate.

Software tests, UI operation, and XML round-trip checks do not constitute hardware validation. Reports retain `physical_write_read_validated: false`. Pre-motion reports also separately record that absence of writing, frequency matching, and creep improvement remain unvalidated.
