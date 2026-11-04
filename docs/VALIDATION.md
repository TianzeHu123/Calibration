# Validation / 验证记录

[中文首页](../README.md) · [English](../README.en.md) · [测试与构建](../CONTRIBUTING.md)

## 2026-11-04 source checks / 源码上传检查

- Environment: Windows, standalone 64-bit Python 3.12.14 with the pinned runtime requirements.
- Command: `python -B -m unittest discover -s . -p "test_stm*.py" -v`.
- 169 test methods passed; zero failures or errors.
- One class containing two native Gwyddion comparison tests was skipped because its independent measured-data fixture is not distributed.
- This is a dated local source check, not a GitHub Actions run or a new EXE/hardware test.

源码检查为 169 项通过，另有 2 项原生对照测试未运行。历史完整环境中的 171 项记录与当前测试数量不同，不能将跳过项算为通过。

Evidence: [upload-checks.json](validation/upload-checks.json). The subsequent documentation update changes no application, test, or executable behavior.

## Existing Windows executable / 既有 EXE

- Build date: 2026-10-15.
- File: `STM_Calib_PicoLITH_2D_Auto.exe`.
- Size: 74,365,478 bytes.
- SHA-256: `29202522c6945219e78d48c504b2aec3b07d203753e20a21d2d52b9b5b031118`.
- Historical validation recorded 171 unit tests, 8 automatic-detection GUI groups, 7 language GUI groups, 8 motion GUI groups, and 11 target-scaling GUI groups.
- The frozen executable itself was checked for startup and clean close. Feature checks used the source application.
- Physical STM write/read validation: **not performed**.

These are historical results, not newly repeated hardware or executable feature tests. The existing executable is uploaded unchanged as a Release asset.

以上是既有构建的历史验证记录。本次保持 EXE 原文件，不把上传检查称为实机验证。

## Source snapshot / 源码快照

The six source files covered by the original release hash manifest still match: the main GUI, `stm_calibration.py`, `stm_auto_detection.py`, `stm_ui_language.py`, `stm_ui_translations.py`, and `stm_motion_ui.py`.

The old manifest did not cover every shared reader/processing file. This repository also includes the currently available shared modules needed to run the app; some have later timestamps. Therefore this source snapshot is not claimed to be a complete bit-for-bit reconstruction of the executable's original build inputs.

原清单覆盖的六个源码文件哈希仍一致，但未覆盖全部共享模块。本仓库包含当前可用的必要共享模块，不能据此声称完整源码集合与原 EXE 的全部构建输入一一相同。

## Data excluded from the repository / 未上传的数据

Raw STM images, experimental arrays, real-image screenshots, old program archives, local environments and the literature archive are excluded. The native-processing comparison NPZ mixes synthetic data with measured topography and is intentionally not distributed in this software upload. Its absence can cause the corresponding native-reference tests to be skipped.

普通单元测试自行生成合成输入。包含实测图的原生处理对照 NPZ 未上传，因此相关测试可能跳过；不能把这些跳过记为通过。

Current upload-time validation is recorded in [upload-checks.json](validation/upload-checks.json), including the runtime, test count, skips and source manifest.
