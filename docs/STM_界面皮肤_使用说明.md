# STM Readback Calibration Workbench: Interface and Appearance

Run `STM_Calib_PicoLITH_2D_Auto.exe` from the latest [release](https://github.com/TianzeHu123/Calibration/releases/latest). Use **APPEARANCE** at the top right to switch themes; the change takes effect immediately. The integrated application includes the features described here.

[Home](../README.md) · [Complete workflow](USER_GUIDE.md)

| Theme | Appearance |
| --- | --- |
| Neon Pulse | Dark background, cyan primary color, and magenta accents; the default punk-style theme |
| Violet Night | Deep purple background with violet and pink accents |
| Amber Terminal | Charcoal background with amber accents |
| Polar Lab | Light background with blue-green accents, suited to bright surroundings |

The two-row navigation on the left contains the original eight feature pages. The **Images & diagnostics** dropdown on the right contains all image and diagnostic views. It updates when features such as binary detection or pre-motion switch the view automatically. **Fit** uses an accent-colored button, and export controls remain visible at the bottom. The **Drift** and **Pre-motion** pages temporarily hide the static calibration center and model panels. Returning to a calibration page restores those panels without changing their settings.

Workflow:

1. Open **01 Input** and import a native STM file or image and the PicoLITH XML actually used for writing.
2. Adjust processing and binary-detection settings in **02 Processing** and **03 Detection**, then select the lattice center in the readback image.
3. Select the distortion model and click **Fit**. Inspect correspondences, residuals, or data support in the views on the right.
4. Once calibration is valid, open **04 Pattern**, import the production target, and export the compensated XML.
5. Open **Drift** or **Pre-motion** when needed. Distance and cycle count are adjusted on the **Pre-motion** page.

The selected theme is saved in `STM_appearance.json` beside the program; this file stores only the appearance name. The selection is restored at the next launch. If the directory is not writable, the theme change still applies for the current session. Delete the file to restore the default appearance.

Scientific plots retain a consistent neutral background, image color scale, and data-marker colors. Switching themes does not change the original data, binary threshold, center, fitted results, compensated coordinates, or pre-motion parameters, and sends no commands to the instrument.

This revision updates the software interface. It adds no hardware performance validation.
