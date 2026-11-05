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

## 2026-11-05 expanded source regression

The official entry point is now `python -B run_tests.py`. It discovers `test_*.py` from the repository root, including the 19 data I/O methods and 12 MI reader methods omitted by the historical `test_stm*.py` pattern. Two new regression methods verify reader inclusion and retention of the legacy STM suite. No application or reader behavior was changed.

Local verification used Linux x86-64, Python 3.12.14, an isolated virtual environment, and the unchanged pinned `requirements.txt`. The host runtime required its existing Tcl/Tk libraries to be added to the dynamic loader path:

```bash
LD_LIBRARY_PATH=/opt/codex/runtimes/codex-primary-runtime/dependencies/python/lib MPLBACKEND=Agg ../calibration-env/bin/python -B run_tests.py
```

- Discovered: 204 test methods.
- Actually run and passed: 202 methods (including all 31 shared reader methods and both discovery checks); 0 failures, 0 errors.
- Unittest output: `Ran 202 tests` and `OK (skipped=1)`.
- The one skip entry is `setUpClass` for `CalibrationProcessingNativeTests`, leaving its 2 methods unrun. Unittest does not include these class-skipped methods in `testsRun`; do not subtract the class skip from the 202 passes or count it as a pass.
- Skip reason in this environment: the native Gwyddion interface requires a Windows 64-bit Gwyddion installation. The independent reference NPZ fixture is also absent, but the native-library check runs first.
- `pip check`: no broken requirements found. [Structured evidence](validation/source-tests-2026-11-05.json) records exact pinned versions and preliminary attempts, including dependency/import errors and the intentional failing discovery check before the pattern fix.

[Windows source CI](../.github/workflows/tests.yml) is configured for pushes, pull requests and manual dispatch on Windows / Python 3.12, installing `requirements.txt` and using the same entry point. Configuration alone is not a successful CI run; consult the actual Actions job for its Python patch version, passes, errors and skip reasons.

This new local result is a Linux source check. It neither replaces the historical 169-pass Windows record above nor validates a Windows EXE build, frozen application startup, GUI interaction or physical STM hardware. The executable and historical validation evidence remain unchanged.

## 2026-11-05 Windows CI source regression

[Push run 42018192885](https://github.com/TianzeHu123/Calibration/actions/runs/42018192885) succeeded on source commit `e45bd918727dc99d2107d48b0c2752f75dececff`. The hosted runner used Windows Server 2025 and x64 Python **3.12.10** (the version resolved for `3.12`), installed the pinned `requirements.txt`, and ran `python -B run_tests.py`.

The job log records **202 methods passed, 0 failures, 0 errors**, including all 31 shared reader methods and both discovery checks. It reports `Ran 202 tests` / `OK (skipped=1)`: one class-level skip leaves the 2 native Gwyddion comparison methods unrun, because the native Gwyddion 64-bit libraries are not installed. The undistributed reference fixture is also absent. This is observed Windows source CI evidence for that commit, not an EXE build, frozen application or instrument test.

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

