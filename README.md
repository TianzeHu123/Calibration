# Calibration

**STM / PicoLITH 二维读回校准工作台 · Tianze**

**STM / PicoLITH 2D readback calibration workbench**

使用已写入的计划点阵及 STM 读回图，拟合指令坐标到读回坐标的映射，再为新的目标点阵计算预补偿坐标。界面支持中文 / English、四种皮肤和手动中心参考。

Fit a command-to-readback map from a written calibration pattern and its STM image, then invert that map to precompensate a new target pattern. The desktop UI supports Chinese / English, four themes and a manually selected readback center.

## 直接使用 / Windows executable

在本私有仓库的 [Releases](https://github.com/TianzeHu123/Calibration/releases) 下载 `STM_Calib_PicoLITH_2D_Auto.exe`，双击启动。无需为 EXE 安装 Python。该附件是 2026-10-15 的既有构建，本次上传未重新打包。

Download `STM_Calib_PicoLITH_2D_Auto.exe` from [Releases](https://github.com/TianzeHu123/Calibration/releases). Python is not required to run the executable. This is the existing 2026-10-15 build, not a rebuild made for this upload.

选择 Gwyddion 图像处理方案时仍需本机安装 64 位 Gwyddion。没有该软件时可先选择“原始数据（不处理）”。详见下方外部依赖。

Gwyddion processing requires a separate local 64-bit Gwyddion installation. Select **Raw data (no processing)** if it is unavailable.

## 功能 / Features

- 读取 PicoView/PicoSPM `.mi`、Gwyddion `.gwy/.gsf` 及常见图片格式；选择数据通道。
- 原亮峰定位、可调阈值的二值区域中心、多阈值与多尺度 LoG 融合定位。
- 计划中心自动计算，读回中心手动选取；允许缺失点，默认要求至少 40% 可靠对应。
- 平移、XY 独立缩放、相似、仿射及正则化二次形变；自动模式比较模型验证结果。
- 拟合后导入新的 PicoLITH XML 点阵，沿用已有模型生成补偿 XML；支持实际目标等比例缩小。
- 独立漂移测量、可配置距离/次数的起点附近预运动，以及导出前的越界、碰撞和模型检查。

Native STM/raster import; selectable channels; peak, binary and multi-method point detection; manual center anchoring; missing-point matching; 2D model fitting; inverse compensation of new targets; target scaling; drift measurement; local pre-motion; guarded XML export.

![English interface, synthetic display](docs/screenshots/language_en_detection.png)

## 操作 / Workflow

1. 导入 STM 读回图，核对通道和图像处理。Import the STM image and check its channel and processing.
2. 导入本次实际写入的 PicoLITH XML。Load the XML actually used for the calibration write.
3. 选择定位方法，检查候选点。Select a detector and inspect the observed candidates.
4. 点选完整计划点阵对应的读回中心，再拟合。Select the complete lattice's readback center, including missing sites, then fit.
5. 检查匹配编号、残差、模型选择及空间支持。Review correspondences, residuals, model choice and spatial support.
6. 导入正式目标点阵，生成补偿并导出新 XML。Import the production target, generate compensation and export a new XML.
7. 在相同读取条件下重新写入、读回，检验实际改善。Validate by a subsequent physical write/read under the same readout conditions.

完整中英操作说明：[Quickstart.zh-en.txt](docs/Quickstart.zh-en.txt)。缩放、皮肤和预运动说明在 [docs](docs/) 中。

## 从源码运行 / Run from source

使用独立的 64 位 Python 3.10 或更新版本，并包含 Tkinter。请勿使用或修改 Blender 自带的 Python。以下为 Windows PowerShell 命令：

Use a standalone 64-bit Python 3.10 or later with Tkinter, not Blender's bundled Python:

```powershell
python -m venv ._stm_calib_env
.\._stm_calib_env\Scripts\python.exe -m pip install -r requirements.txt
.\._stm_calib_env\Scripts\python.exe STM_PICOLITH_Calibration_Exe_GUI.py
```

依赖版本来自原项目环境的包元数据。`stm_workbench/` 仅包含本应用需要的共享读取/处理模块，不是另一个完整工作台。

Dependency pins come from the original project's package metadata. `stm_workbench/` contains only the shared readers and processing modules needed by this application.

### Gwyddion 外部依赖 / External processing dependency

本程序不分发 Gwyddion DLL。相关处理通过 `ctypes` 调用已安装的 64 位 Gwyddion；可通过 `GWYDDION_HOME` 指向其安装目录或 `bin` 目录。当前自动查找路径还包括 `C:/Program Files/Gwyddion` 与 `D:/Program Files/Gwyddion`。

Gwyddion DLLs are not bundled. Processing uses an installed 64-bit Gwyddion library through `ctypes`. Set `GWYDDION_HOME` to its installation or `bin` directory if necessary. See [source attribution and license](stm_workbench/third_party/gwyddion/README.md).

## 测试和构建 / Tests and build

```powershell
.\._stm_calib_env\Scripts\python.exe -B -m unittest discover -s . -p "test_stm*.py" -v
.\._stm_calib_env\Scripts\python.exe -m pip install -r requirements-build.txt
.\build_stm_calib_exe.bat
```

构建输出为 `dist/STM_Calib_PicoLITH_2D_Auto.exe`。干净仓库不包含原始实验图像及原生 Gwyddion 对照 NPZ；依赖这些文件/库的测试可能跳过，跳过不等于验证通过。当前上传检查与既有 EXE 的验证范围见 [VALIDATION.md](docs/VALIDATION.md)。

Build output: `dist/STM_Calib_PicoLITH_2D_Auto.exe`. Experimental images and the native Gwyddion comparison NPZ are not included. Tests needing those files/libraries may be skipped; a skip is not a pass. See [VALIDATION.md](docs/VALIDATION.md) for the current upload checks and the historical executable's validation scope.

## 结果边界 / Interpretation

校准目标是在固定读取条件下使读回图案接近期望图案。默认共用 512×512 画布不构成绝对 nm 尺度标定；候选点数不是写入成功数，40% 是可靠匹配门槛，拟合 RMSE 不是实际制造精度。

Readback consistency under a fixed protocol is the target. The shared 512×512 canvas is not an absolute nanometre calibration. Candidate count is not writing yield; 40% is the minimum matched-plan fraction, and fitted RMSE is not physical fabrication accuracy.

多算法融合并不保证优于二值法。在既有真实样例中，二值阈值 70、内点容差 4 px 得到 40/64 对应点、拟合 RMSE 约 2.4708 px；融合模式未达到匹配门槛。周期歧义仍需中心参考和人工检查。

Fusion is not guaranteed to outperform binary detection. In the existing real-image diagnostic, binary threshold 70 and a 4 px inlier tolerance gave 40/64 correspondences and fitted RMSE about 2.4708 px; fusion did not meet the matching requirement. Periodic indexing ambiguity still needs manual anchoring and review.

本仓库首次上传设为 **Private**。保留第三方源文件及其原许可证；本次整理未新增或替换第三方许可。

This repository is initially **private**. Third-party sources retain their existing notices and licenses; this upload does not replace them.
