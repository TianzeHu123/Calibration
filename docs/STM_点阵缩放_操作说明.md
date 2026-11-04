# Actual Pattern Scaling

Run `STM_Calib_PicoLITH_2D_Auto.exe` from the latest [release](https://github.com/TianzeHu123/Calibration/releases/latest). The integrated application includes the scaling feature described here, four appearance themes, native STM import, binary and fusion detection, new-pattern compensation, drift measurement, and start pre-motion. When built from source, the executable is placed in `dist/`.

[Home](../README.md) · [Complete workflow](USER_GUIDE.md)

## Workflow

1. Follow the calibration workflow: import the test XML actually used for writing and the STM readback image, select the center, and fit the model. An existing valid calibration remains usable even if the compensated coordinates of the original pattern exceed the bounds.
2. Open **04 Pattern** on the left. Keep **Use original pattern** to shrink the original pattern, or import the XML for a new production pattern first.
3. Under **Actual size / uniform scaling**, click **Auto shrink to exportable range**. You can also enter a percentage: `80` makes the original target width, height, and point spacing 80% of their original values. The percentage must be greater than 0 and no greater than 100.
4. Check the displayed scale and the **Target / compensated points** view on the right. Once the checks pass, click **Export XML…**. The report records the original target, actual scale, target center, scaled target, and compensated coordinates.
5. Click **Reset to 100%** to restore the original size. Importing another target XML or clicking **Use original pattern** also resets the scale to 100%, so the previous pattern's scale is not carried over.

Entering a scale automatically regenerates compensation. Export is blocked while the field is empty, the scale is invalid, or coordinates still exceed the bounds. Each calculation starts from the original XML: setting 80% and then 60% produces 60% of the original pattern, not 48%.

## What scaling changes

Scaling changes the actual target size and the exported point positions. For an original target `p`, bounding-box center `c`, and scale `s`, the new target is:

`p_new = c + s * (p - c)`

The existing command-to-readback model `F` is then inverted again to obtain `command = F⁻¹(p_new)`. Simply scaling the compensated commands would change the readback pattern's shape under a nonlinear model.

The target's bounding-box center stays fixed. This is distinct from the readback center selected manually during calibration. The manually selected center, model, matched points, and fitted residuals are retained. The original XML is not overwritten, no points are clipped, and point order and Colors / Operation settings are preserved. The test-point coordinates already used for calibration are not scaled either.

The default shared canvas checks the XML range of **0–511**, including coordinates after integer export. Custom nm mode uses its actual coordinate mapping and scan range rather than imposing 0–511.

Auto shrink searches for a large candidate size that passes the checks; it does not guarantee the mathematical maximum scale. Checks cover compensation bounds, rounding collisions, model validity, reliable coverage for quadratic models, and forward-check error. Even if continuous coordinates are inside the window, export is blocked when rounding makes multiple points coincide.

If the pattern center itself is unreachable, shrinking alone may have no solution. The software explains the reason, and the target XML must be repositioned first. It does not move the center automatically or clamp out-of-bounds points to the edge.

This feature only changes files for subsequent writing. Passing software checks does not establish that physical STM writing and readback have been validated.

## Historical offline checks during scaling development

The development record reported 154 automated tests and 11 groups of scaling UI checks passing, plus successful executable launch and closure. Using the earlier `测试.mi` and `8-bits.xml` files with the existing 4 px inlier tolerance for offline diagnosis retained 40/64 matches. After shrinking the original pattern to approximately 53.38%, the 64 exported points spanned X=251–511 and Y=120–378. The calibration model and manually selected center were unchanged. This result was not validated by another physical STM write. The original sample data are not distributed with this repository, and 53.38% is not an expected scale for every image.

See [VALIDATION.md](VALIDATION.md) for the scope of the current source-upload checks and integrated executable validation.
