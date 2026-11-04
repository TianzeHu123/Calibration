# Calibration

**STM / PicoLITH 二维读回校准工作台 · Tianze**

[English](README.en.md) · [下载 EXE](https://github.com/TianzeHu123/Calibration/releases/latest) · [操作指南](docs/USER_GUIDE.md) · [安装与排错](docs/INSTALLATION.md) · [算法说明](docs/ALGORITHMS.md)

Calibration 使用**实际写入的计划点阵 + STM 读回图**建立二维映射，再为新的目标点阵计算预补偿坐标，输出 PicoLITH 可读取的 XML。适用于 PicoSPM / PicoView / PicoLITH 的离线读回校准流程。

当前目标是在**固定读取条件下，使再次读回的图案接近期望图案**。软件测试已完成，实际 STM 再写入与读回效果尚未验证。

![中文界面，使用合成图像展示](docs/screenshots/language_zh.png)

## 目录

- [功能与范围](#features)
- [快速开始](#quick-start)
- [工作流程](#workflow)
- [输入与输出](#formats)
- [源码运行](#source)
- [项目结构](#structure)
- [验证状态](#validation)
- [文档与协作](#documentation)
- [许可与致谢](#license)

<a id="features"></a>

## 功能与范围

| 功能 | 当前实现 |
| --- | --- |
| 原始 STM 数据 | MI、GWY、GSF 读取与通道选择；保留原始数据和有效像素信息 |
| 普通图片 | JPG、PNG、单页 TIFF 等；保留高位深灰度，彩色图转换为亮度 |
| 图像处理 | 原始数据模式；Gwyddion 平面校正、逐行校正、划痕检测与修复 |
| 点定位 | 亮峰、可调阈值二值区域中心、多阈值与多尺度 LoG 融合 |
| 对应关系 | 计划中心自动计算、读回中心手动点选；允许缺失点和未匹配候选 |
| 二维形变 | 平移、XY 独立缩放、相似、仿射、正则化二次；自动比较仿射与二次模型 |
| 新点阵补偿 | 拟合后导入不同点数、规则或不规则的 Point / RectArray 点阵，沿用已有模型求逆 |
| 实际尺寸缩小 | 保持目标中心，等比例缩小目标后重新求逆；检查导出坐标及取整碰撞 |
| 漂移与预运动 | 独立图像漂移测量；正式起点附近 X / Y / XY 往复轨迹生成 |
| 界面 | 中文 / English、四种皮肤、Tianze 小标 |

本程序读取本地文件并导出文件，不连接或执行 STM。当前未实现控制器实时蠕变/迟滞补偿、自动监控采集目录或任意 PicoLITH 图元支持。

<a id="quick-start"></a>

## 快速开始

1. 登录具有本私有仓库访问权限的 GitHub 账号，打开 [最新 Release](https://github.com/TianzeHu123/Calibration/releases/latest)。
2. 下载 `STM_Calib_PicoLITH_2D_Auto.exe`，放在有写权限的独立文件夹中运行。**运行 EXE 无需 Python**。
3. 如未安装 64 位 Gwyddion，在“02 图像处理”选择**原始数据（不处理）**；使用完整处理流程则需安装并配置 Gwyddion。
4. 准备一份 STM 读回图及本次实际写入的 PicoLITH XML，按下方流程操作。

Release 附件为 **2026-10-15 的既有构建**；2026-11-04 上传时未重新打包。下载校验、源码安装和常见错误见 [安装与排错](docs/INSTALLATION.md)。

<a id="workflow"></a>

## 工作流程

```mermaid
flowchart LR
    A["实际写入 XML"] --> C["匹配与二维拟合"]
    B["STM 读回图"] --> P["处理、定位、手选中心"]
    P --> C
    C --> M["指令到读回模型 F"]
    T["新的目标 XML"] --> I["逆解补偿 F⁻¹"]
    M --> I
    I --> G["范围、空间支持与取整检查"]
    G --> X["新 XML 与 JSON 报告"]
    X --> V["仪器写入后独立读回验证"]
```

1. **01 输入**：导入读回图和实际写入的标定 XML，核对通道。使用 Current 图时手动选择相应通道。
2. **02 图像处理**：比较原图和处理图，检查划痕修复掩膜。
3. **03 点定位**：选择定位方法，调节阈值与面积，检查实际候选点。
4. **手选中心并拟合**：点选完整计划点阵对应的读回中心，包括未成功写入的位置；点击“拟合补偿”。
5. **检查诊断**：查看匹配编号、连线、残差、模型选择和空间支持，排除整周期错配。
6. **04 新点阵**：导入正式目标 XML；越界时可选择实际尺寸缩小，然后导出补偿文件。
7. **实机验证**：在相同读写与预运动条件下再次写入、读回，独立评价误差。

默认图像与计划共用 **512×512 画布**，XML 坐标为 **0–511**，无需输入 nm 尺寸。其他分辨率按画布映射；图像像素与 XML 单位并非始终数值相等。完整步骤见 [操作指南](docs/USER_GUIDE.md)。

<a id="formats"></a>

## 输入与输出

| 类别 | 格式与含义 |
| --- | --- |
| 标定图像 | `.mi`、`.gwy`、`.gsf`；`.jpg/.jpeg`、`.png`、单页 `.tif/.tiff` 等 |
| 标定计划 | 实际执行过的 PicoLITH `.xml`，支持 `Point` 和 `RectArray` |
| 新目标 | 相同受支持几何类型的 XML；坐标代表**期望读回位置** |
| 可选参考 | 参考图片；不能替代实际写入的标定 XML |
| 补偿输出 | 默认建议文件名 `<目标名>_corrected.xml`；独立 Point，保留显式点及按所选规则展开的顺序与相关 Colors / Operation 参数 |
| 检查报告 | 与 XML 同名的 `.calibration.json`，记录模型、匹配、处理、目标与导出检查 |

MI 支持二维 Image 的 BINARY / BINARY_32；多页 TIFF 需先导出所需单帧；SXM / SPM / NID 原始格式当前不支持。默认整数导出。RectArray 展开顺序和小数坐标支持仍需在 PicoLITH 实机侧核验。详细限制见 [操作指南](docs/USER_GUIDE.md)。

<a id="source"></a>

## 源码运行

建议使用已验证的 **Windows 64 位、独立 Python 3.12、Tkinter** 环境，不使用 Blender Python。在仓库根目录运行：

```powershell
py -3.12 -m venv ._stm_calib_env
.\._stm_calib_env\Scripts\python.exe -m pip install -r requirements.txt
.\._stm_calib_env\Scripts\python.exe STM_PICOLITH_Calibration_Exe_GUI.py
```

如何下载源码、配置 Gwyddion、运行测试及打包：[安装与排错](docs/INSTALLATION.md)、[开发与贡献说明](CONTRIBUTING.md)。

<a id="structure"></a>

## 项目结构

```text
Calibration/
├── STM_PICOLITH_Calibration_Exe_GUI.py  # Tkinter 桌面入口与流程
├── stm_image_io.py                    # 原始 STM / 图片统一读取
├── stm_calib_processing.py            # 校准用图像处理及掩膜
├── stm_binary.py / stm_auto_detection.py
├── stm_calibration.py / stm_nonlinear.py
├── stm_picolith.py / stm_target_scaling.py
├── stm_drift.py / stm_preconditioning.py / stm_motion_ui.py
├── stm_themes.py / stm_ui_language.py / stm_ui_translations.py
├── stm_workbench/                     # 必需的共享读取和处理模块
├── test_stm*.py                       # 自动化测试
├── docs/                             # 操作、算法、截图与验证记录
├── requirements*.txt                  # 运行与构建依赖
└── build_stm_calib_exe.bat             # Windows EXE 构建入口
```

<a id="validation"></a>

## 验证状态

- **2026-11-04 源码检查**：Windows / Python 3.12.14 下，169 项测试通过；2 项原生 Gwyddion 对照测试因未分发实测数据夹具而未运行。
- **既有 EXE**：历史记录包含源码功能与 GUI 检查；冻结 EXE 本身验证了启动及正常关闭。
- **硬件效果**：尚未完成再次 STM 写入、读回验证。

40% 是可靠匹配点占计划点的门槛，**不是写入成功率**；拟合 RMSE **不是制造精度**。共享画布也不是绝对 nm 标尺。融合定位不保证优于二值法，周期歧义仍需人工核查。详见 [验证记录](docs/VALIDATION.md) 和 [算法说明](docs/ALGORITHMS.md)。

<a id="documentation"></a>

## 文档与协作

| 文档 | 内容 |
| --- | --- |
| [操作指南](docs/USER_GUIDE.md) | 从导入、选中心、拟合到新点阵导出的完整流程 |
| [安装与排错](docs/INSTALLATION.md) | EXE、源码、Gwyddion、启动和依赖问题 |
| [算法说明](docs/ALGORITHMS.md) | 前向/逆向映射、匹配、模型选择及能力边界 |
| [实际点阵缩放](docs/STM_点阵缩放_操作说明.md) | 真实尺寸缩放与边界检查 |
| [漂移与起点预运动](docs/STM_漂移测量与起点预运动_操作说明.md) | 参数、执行顺序和报告含义 |
| [皮肤说明](docs/STM_界面皮肤_使用说明.md) | 四种主题与设置保存 |
| [开发与贡献](CONTRIBUTING.md) | 测试、构建、问题反馈和修改提交 |
| [更新记录](CHANGELOG.md) | 发布与文档变更 |

可通过本仓库 [Issues](https://github.com/TianzeHu123/Calibration/issues) 提交复现步骤和已脱敏的日志。原始实验数据未随软件仓库上传。

<a id="license"></a>

## 许可与致谢

本仓库当前为 **Private**，尚未为项目整体指定新的许可证。第三方代码保留原有许可和署名，不能将本项目视为已采用 MIT 等许可证。

Gwyddion 相关来源、GPL-2.0-or-later 标注、原始许可证及本地移植说明见 [第三方说明](stm_workbench/third_party/gwyddion/README.md)。数值与图像处理使用 NumPy、SciPy、scikit-image、Pillow、Matplotlib 等依赖，版本见 [requirements.txt](requirements.txt)。

项目账号：[TianzeHu123](https://github.com/TianzeHu123)。
