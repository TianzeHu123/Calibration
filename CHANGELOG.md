# 更新记录 / Changelog

[中文首页](README.md) · [English](README.en.md)

这里只记录有依据的发布与文档变化。EXE 构建日期、上传日期和文档日期分别记录。

## 2026-11-04 — GitHub 文档整理 / Documentation

- 整理中文首页和独立英文入口，增加功能范围、流程图、输入输出和目录导航。
- 补齐安装与排错、详细操作、算法与边界、开发与贡献说明。
- 将旧操作说明的启动入口统一为当前 Auto Release；标明历史验证文件与测试结果的来源范围。
- 更新说明，不修改应用行为，不重新构建 EXE。

## 2026-11-04 — 首次私有仓库上传 / Initial private import

- 仓库：`TianzeHu123/Calibration`，默认分支 `main`。
- 初始提交：`cefdccedff7d65d8a27f2d58c5b2850cfe1b96c2`。
- 上传应用源码、必要共享模块、测试、依赖清单和第三方来源说明。
- Windows / Python 3.12.14：169 项测试通过；2 项原生对照测试未运行，原因见 [验证记录](docs/VALIDATION.md)。
- 实验原始数据、实测对照 NPZ、本地环境及旧发布包未上传。

## v2026.10.15 — 既有桌面构建 / Existing desktop build

[Release](https://github.com/TianzeHu123/Calibration/releases/tag/v2026.10.15)

集成原始 STM 读取、二维拟合、新目标补偿、实际缩放、二值与融合定位、漂移测量、起点预运动、中英文与四种皮肤。该既有构建于 2026-11-04 原样上传。

历史测试范围与 EXE 哈希见 [VALIDATION.md](docs/VALIDATION.md)。此版本未完成 STM 实际再写入与读回验证。
