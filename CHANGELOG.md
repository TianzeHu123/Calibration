# Changelog

[Home](README.md) · [中文](README.zh-CN.md)

Only evidence-backed release and documentation changes are recorded here. EXE build dates, upload dates and documentation dates are recorded separately.

## 2026-11-04 — English documentation

- Make English the default project documentation and retain the Chinese homepage as `README.zh-CN.md`.
- Translate project explanations and update navigation without changing application behavior or rebuilding the EXE.

## 2026-11-04 — GitHub documentation

- Organize the Chinese homepage and a separate English entry point, adding the feature scope, workflow diagram, inputs/outputs and directory navigation.
- Add installation and troubleshooting, detailed usage, algorithms and limitations, and development and contribution instructions.
- Update the launch instructions in older guides to use the current Auto Release; identify the provenance and scope of historical validation files and test results.
- Update documentation without changing application behavior or rebuilding the EXE.

## 2026-11-04 — Initial private import

- Repository: `TianzeHu123/Calibration`; default branch: `main`.
- Initial commit: `cefdccedff7d65d8a27f2d58c5b2850cfe1b96c2`.
- Upload the application source, required shared modules, tests, dependency lists and third-party provenance notes.
- Windows / Python 3.12.14: 169 tests passed; 2 native comparison tests were not run. See the [validation record](docs/VALIDATION.md) for the reason.
- Exclude original experimental data, measured-data reference NPZ files, local environments and old release packages.

## v2026.10.15 — Existing desktop build

[Release](https://github.com/TianzeHu123/Calibration/releases/tag/v2026.10.15)

Integrates native STM reading, 2D fitting, new-target compensation, actual target scaling, binary and fused detection, drift measurement, start-point pre-motion, Chinese/English UI and four skins. This existing build was uploaded unchanged on 2026-11-04.

See [VALIDATION.md](docs/VALIDATION.md) for the historical test scope and EXE hash. Physical STM write/read validation has not been completed for this version.
