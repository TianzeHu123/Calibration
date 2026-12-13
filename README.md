# Calibration

> **Internal beta — please do not download, install, or run this software.**
> This version is intended only for authorized internal testers.

A desktop workbench for calibrating two-dimensional PicoLITH patterns against scanning tunneling microscopy (STM) readback images.

**STM / PicoLITH 2D readback calibration workbench · Tianze**

[中文](README.zh-CN.md) · [Installation](docs/INSTALLATION.md) · [User guide](docs/USER_GUIDE.md) · [Algorithms](docs/ALGORITHMS.md)

Calibration fits a two-dimensional **command-to-readback map** from an executed calibration pattern and its STM image. It then inverts that map to generate a compensated PicoLITH XML for a new target pattern.

The goal is consistent readback under a fixed measurement protocol. **Physical improvement from a subsequent STM write/read has not yet been validated.** This is a local desktop file-processing application; it does not connect to or operate an STM controller.

![English interface using a synthetic image](docs/screenshots/language_en_detection.png)

## Contents

- [Features](#features)
- [Quick start](#quick-start)
- [Workflow](#workflow)
- [Supported files](#supported-files)
- [Run from source](#run-from-source)
- [Project structure](#project-structure)
- [Validation and limits](#validation-and-limits)
- [Documentation and contributing](#documentation-and-contributing)
- [License and acknowledgements](#license-and-acknowledgements)

## Features

- Native MI / GWY / GSF import, channel selection, and common raster images.
- Optional Gwyddion plane leveling, row alignment and scar repair, with explicit masks.
- Peak detection, adjustable binary centroids, and multi-threshold / multi-scale LoG fusion.
- Automatic planned center and manually selected readback center; missing sites remain missing.
- Translation, axis scaling, similarity, affine and regularized quadratic models.
- New Point / RectArray targets compensated without refitting the calibration.
- Actual target downscaling with bounds, inverse-model and quantization checks.
- Independent drift measurement and configurable local pre-motion near the first writing point.
- Chinese / English UI and four themes.

## Quick start

Internal testers should use the build and instructions provided by the project maintainer. If 64-bit Gwyddion is unavailable, choose **Raw data (no processing)** on the processing page.

## Workflow

```mermaid
flowchart LR
    A["Executed calibration XML"] --> C["Point matching and 2D fitting"]
    B["STM readback"] --> P["Processing, detection and manual center"]
    P --> C
    C --> M["Command-to-readback model F"]
    T["New target XML"] --> I["Inverse compensation"]
    M --> I
    I --> G["Bounds, spatial support and quantization checks"]
    G --> X["New XML and JSON report"]
    X --> V["Independent physical write/read validation"]
```

1. Import the STM readback and the XML **actually used** for the calibration write.
2. Select the intended channel and processing method. Automatic channel selection prefers height/topography; select Current explicitly when needed.
3. Inspect detected points. Binary detection exposes threshold, polarity and area limits; automatic fusion also displays review-only candidates.
4. Select the readback counterpart of the **complete planned pattern's center**, including missing sites. Do not use the mean of surviving dots.
5. Fit and review indices, correspondences, residuals, model selection and spatial support.
6. Import a new target XML. Its coordinates specify desired readback positions. Invert the existing model; downscale the actual target if appropriate.
7. Export the compensated XML and its `.calibration.json` report.
8. Evaluate a subsequent independent write/read using the same read/write and pre-motion conditions.

The default shared canvas is **512×512**, with XML coordinates **0–511**; no nanometre dimensions are needed. Other image resolutions are mapped to this canvas. This convention does not establish an absolute physical length scale.

See the [detailed user guide](docs/USER_GUIDE.md) for scan-area selection, matching diagnostics, new-target export and validation. A compact [quickstart](docs/Quickstart.zh-en.txt) is also available; its existing filename is retained for link compatibility.

## Supported files

| Input/output | Support |
| --- | --- |
| Native STM | `.mi` Image BINARY / BINARY_32, `.gwy`, `.gsf`, with available channel metadata |
| Raster images | JPG / JPEG, PNG, single-page TIFF and other Pillow-readable images; 16-bit grayscale preserved |
| Plan and target | PicoLITH XML `Point` / `RectArray`; arbitrary numbers and arrangements of these points |
| Optional reference | Reference image, in addition to the executed calibration XML |
| Output | Independent Point XML and JSON report; explicit Point order and the selected array-expansion order retained, with associated operation/color settings |

Multi-frame images must first be exported as individual frames. ASCII MI, MI spectroscopy, SXM / SPM / NID native readers and unrestricted PicoLITH geometry are not implemented. Integer output is the default. RectArray expansion order and decimal coordinate support still need instrument-side verification.

## Run from source

Recommended verified environment: **64-bit Windows, standalone Python 3.12 with Tkinter**. Do not use Blender's Python. From the repository root:

```powershell
py -3.12 -m venv ._stm_calib_env
.\._stm_calib_env\Scripts\python.exe -m pip install -r requirements.txt
.\._stm_calib_env\Scripts\python.exe STM_PICOLITH_Calibration_Exe_GUI.py
```

Gwyddion processing additionally requires a local 64-bit Gwyddion installation. Its DLLs are not bundled. [Installation details](docs/INSTALLATION.md) · [Tests and build](CONTRIBUTING.md).

## Project structure

```text
Calibration/
|-- STM_PICOLITH_Calibration_Exe_GUI.py   # Tkinter application and workflow
|-- stm_image_io.py                     # Native STM and raster input
|-- stm_calib_processing.py             # Processing and observation masks
|-- stm_binary.py / stm_auto_detection.py
|-- stm_calibration.py / stm_nonlinear.py
|-- stm_picolith.py / stm_target_scaling.py
|-- stm_drift.py / stm_preconditioning.py / stm_motion_ui.py
|-- stm_themes.py / stm_ui_language.py / stm_ui_translations.py
|-- stm_workbench/                      # Required shared readers and processing
|-- test_stm*.py                        # Automated tests
|-- docs/                              # Guides, screenshots and validation
|-- requirements*.txt                   # Runtime and build dependencies
`-- build_stm_calib_exe.bat              # Windows packaging entry point
```

`stm_workbench/` is the subset of shared modules required by this application, not a separate complete workbench.

## Validation and limits

The 2026-11-04 source check passed **169 tests** on Windows / Python 3.12.14. Two native Gwyddion comparison tests were not run because their measured-data fixture is not distributed. See the [validation record](docs/VALIDATION.md).

- The 40% criterion is reliable matched-plan coverage, not physical writing yield.
- Fitted RMSE and spatial holdout errors do not establish fabrication accuracy.
- Periodic indexing ambiguity requires manual anchoring and inspection.
- Fusion may perform worse than binary detection on a particular image.
- Drift measurement is diagnostic; it is not automatically added to static compensation.
- Local pre-motion is not a calibrated creep inverse model or a controller safety interlock.
- A calibration depends on the reading/writing protocol and motion history.

## Documentation and contributing

- [Algorithms and capability boundaries](docs/ALGORITHMS.md)
- [Target scaling](docs/STM_点阵缩放_操作说明.md)
- [Drift and local pre-motion](docs/STM_漂移测量与起点预运动_操作说明.md)
- [Themes](docs/STM_界面皮肤_使用说明.md)
- [Contributing, testing and packaging](CONTRIBUTING.md)
- [Changelog](CHANGELOG.md)

Report reproducible issues through this repository's [Issues](https://github.com/TianzeHu123/Calibration/issues), using synthetic examples or data you are authorized to share.

## License and acknowledgements

Original contributions to Calibration that the project authors have the right to license are licensed under the [GNU General Public License](LICENSE), version 3 or (at your option) any later version (GPL-3.0-or-later). Third-party code retains its original copyright notices and licenses. The internal beta notice is a request, not an additional license condition.

The Gwyddion source attribution, GPL-2.0-or-later notices and local port details are preserved in the [third-party documentation](stm_workbench/third_party/gwyddion/README.md). Dependency versions are listed in [requirements.txt](requirements.txt).

Project account: [TianzeHu123](https://github.com/TianzeHu123).
