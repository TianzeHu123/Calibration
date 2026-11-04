# Validation

[Home](../README.md) · [中文](../README.zh-CN.md) · [Tests and builds](../CONTRIBUTING.md)

## 2026-11-04 source checks

- Environment: Windows, standalone 64-bit Python 3.12.14 with the pinned runtime requirements.
- Command: `python -B -m unittest discover -s . -p "test_stm*.py" -v`.
- 169 test methods passed; zero failures or errors.
- One class containing two native Gwyddion comparison tests was skipped because its independent measured-data fixture is not distributed.
- This is a dated local source check, not a GitHub Actions run or a new EXE/hardware test.

The source check recorded 169 passes, with 2 native comparison tests not run. The historical record of 171 tests used the complete local environment and differs from the current count. Skipped tests must not be counted as passes.

Evidence: [upload-checks.json](validation/upload-checks.json). The subsequent documentation update changes no application, test, or executable behavior.

## Existing Windows executable

- Build date: 2026-10-15.
- File: `STM_Calib_PicoLITH_2D_Auto.exe`.
- Size: 74,365,478 bytes.
- SHA-256: `29202522c6945219e78d48c504b2aec3b07d203753e20a21d2d52b9b5b031118`.
- Historical validation recorded 171 unit tests, 8 automatic-detection GUI groups, 7 language GUI groups, 8 motion GUI groups, and 11 target-scaling GUI groups.
- The frozen executable itself was checked for startup and clean close. Feature checks used the source application.
- Physical STM write/read validation: **not performed**.

These are historical results, not newly repeated hardware or executable feature tests. The existing executable is uploaded unchanged as a Release asset. Upload checks are not instrument validation.

## Source snapshot

The six source files covered by the original release hash manifest still match: the main GUI, `stm_calibration.py`, `stm_auto_detection.py`, `stm_ui_language.py`, `stm_ui_translations.py`, and `stm_motion_ui.py`.

The old manifest did not cover every shared reader/processing file. This repository also includes the currently available shared modules needed to run the app; some have later timestamps. Therefore this source snapshot is not claimed to be a complete bit-for-bit reconstruction of the executable's original build inputs.

## Data excluded from the repository

Raw STM images, experimental arrays, real-image screenshots, old program archives, local environments and the literature archive are excluded. The native-processing comparison NPZ mixes synthetic data with measured topography and is intentionally not distributed in this software upload. Its absence can cause the corresponding native-reference tests to be skipped. Skipped tests must not be counted as passes.

The ordinary unit tests generate their own synthetic inputs.

Current upload-time validation is recorded in [upload-checks.json](validation/upload-checks.json), including the runtime, test count, skips and source manifest.
