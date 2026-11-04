# Contributing

[Home](README.md) · [中文](README.zh-CN.md) · [Changelog](CHANGELOG.md)

Collaborators with access to this private repository can submit issues and changes. Keep contributions focused and reproducible, preserve original data, inputs and third-party licenses, and state whether the evidence is synthetic, software-only or instrument-validated.

## Environment

Follow the [installation guide](docs/INSTALLATION.md) to create a standalone Python 3.12 environment. Do not use Blender's Python or commit virtual environments, credentials, build directories or experimental data you are not authorized to share.

## Tests

Run from the repository root:

```powershell
.\._stm_calib_env\Scripts\python.exe -B -m unittest discover -s . -p "test_stm*.py" -v
```

The clean-environment result recorded on 2026-11-04 was 169 passing tests, with one class containing two native comparison tests skipped because its measured-data fixture was unavailable. Machines without the native libraries may skip additional tests. Report the actual number of tests run, failed and skipped; skipped tests do not count as passes.

The recorded 169 passing tests are a dated local result, not a CI badge or a promise for every environment. Native-reference fixtures are not distributed. See [VALIDATION.md](docs/VALIDATION.md).

For numerical or export changes, cover the relevant cases: missing points, periodic correspondence, center constraints, out-of-bounds coordinates, integer collisions and preservation of XML parameters. For UI changes, check Chinese and English labels, threshold previews and result invalidation. Documentation changes only require checks of links, example commands and actual UI names.

## Build a Windows EXE

Install the pinned build dependencies before running the existing script:

```powershell
.\._stm_calib_env\Scripts\python.exe -m pip install -r requirements-build.txt
.\build_stm_calib_exe.bat
```

Output: `dist/STM_Calib_PicoLITH_2D_Auto.exe`.

The script uses the project's `._stm_calib_env` and checks the Python interpreter source and Tkinter. If the environment is missing, it attempts to create one using `py -3`. Its fallback installation for missing packages does not use the full pinned requirements, so explicitly install `requirements-build.txt` first for reproducible builds. The script updates generated spec, build and dist artifacts. Review the diff before committing to avoid adding local machine paths to the repository.

Alternatively, use the repository's spec file in an environment with the build dependencies installed:

```powershell
.\._stm_calib_env\Scripts\python.exe -m PyInstaller --noconfirm STM_Calib_PicoLITH_2D_Auto.spec
```

The build uses one-file/windowed packaging, the TIFF plugin, and `runtime_tmpdir='.'`. It does not bundle Gwyddion DLLs. Build on Windows for the Windows executable. A fresh build is not expected to have the historical Release's hash.

## Release checks

1. Record the Git commit, Python/dependency versions, test results and reasons for skipped tests.
2. Launch the new EXE from a writable folder and check image import, channel selection, detection, center selection, fitting, XML export and normal exit.
3. Record the file size and SHA-256. State which checks used the source application and which used the frozen EXE.
4. When uploading a Release, distinguish software validation from instrument validation. Do not change the validation conclusions for a historical EXE.
5. Preserve dependency attribution and licenses. Do not include original experimental data in the source or release assets.

This repository currently has no GitHub Actions CI configured. These checks are run and recorded locally. Do not add CI or hardware-validation badges for checks that have not been performed.

## Reporting issues

Include the following in [Issues](https://github.com/TianzeHu123/Calibration/issues):

- Application version or Git commit; Windows/Python/Gwyddion versions; whether you ran the EXE or source.
- Minimal reproduction steps, the expected result and the actual error text.
- Input format, image dimensions, channel, processing method, detection parameters, center and model.
- A minimal synthetic example that can be shared; sanitized reports or screenshots if needed.

Reports may contain local paths and experimental parameters. Review them before uploading. Do not include passwords, access tokens or data you are not authorized to share in issues, logs or screenshots.

## Pull requests

Create a branch and pull request for one issue at a time. Describe the problem, the final behavior, validation commands and results. Update the relevant documentation when inputs/outputs or UI workflows change. Avoid unrelated changes to code or third-party source files.

Prefer small PRs with a concrete before/after description and relevant validation. Keep observed points independent of fitted targets, retain export gates, and do not convert software checks into claims of physical accuracy.

A project-wide license has not yet been specified. See the [Gwyddion documentation](stm_workbench/third_party/gwyddion/README.md) for third-party provenance.
