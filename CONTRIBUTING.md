# 开发与贡献 / Contributing

[中文首页](README.md) · [English](README.en.md) · [更新记录](CHANGELOG.md)

本私有仓库接受有访问权限的协作者提交问题与修改。请保持修改范围清晰，保留原始数据、输入文件和第三方许可。

Contributions should be focused, reproducible, and explicit about whether evidence is synthetic, software-only, or instrument-validated.

## 环境 / Environment

按 [安装说明](docs/INSTALLATION.md) 创建独立 Python 3.12 环境。不要使用 Blender Python，不提交虚拟环境、凭据、构建目录或未经授权的实验数据。

## 测试 / Tests

在仓库根目录执行：

```powershell
.\._stm_calib_env\Scripts\python.exe -B -m unittest discover -s . -p "test_stm*.py" -v
```

2026-11-04 的干净环境记录为 169 项通过，另有一个包含两项测试的原生对照类因缺失实测数据夹具跳过。其他机器缺少原生库时可能有更多跳过。报告实际运行、失败和跳过数量；跳过不算通过。

The recorded 169 passing tests are a dated local result, not a CI badge or a promise for every environment. Native-reference fixtures are not distributed. See [VALIDATION.md](docs/VALIDATION.md).

数值或导出修改应覆盖缺失点、周期对应、中心约束、越界、整数重合、XML 参数保留等相关案例。界面修改需检查中英文显示、阈值预览和结果失效行为。文档修改检查链接、示例命令和实际 UI 名称即可。

## 打包 / Build a Windows EXE

先安装锁定构建依赖，再调用现有脚本：

```powershell
.\._stm_calib_env\Scripts\python.exe -m pip install -r requirements-build.txt
.\build_stm_calib_exe.bat
```

输出：`dist/STM_Calib_PicoLITH_2D_Auto.exe`。

脚本使用项目 `._stm_calib_env`，检查 Python 来源和 Tkinter；缺少环境时会尝试用 `py -3` 建立。其缺包回退安装没有使用完整锁定清单，因此复现构建应先显式安装 `requirements-build.txt`。脚本会更新生成的 spec、build 和 dist 产物；提交前检查差异，避免把本机路径写回仓库。

也可在已安装构建依赖的环境使用仓库 spec：

```powershell
.\._stm_calib_env\Scripts\python.exe -m PyInstaller --noconfirm STM_Calib_PicoLITH_2D_Auto.spec
```

The build uses one-file/windowed packaging, the TIFF plugin, and `runtime_tmpdir='.'`. It does not bundle Gwyddion DLLs. Build on Windows for the Windows executable. A fresh build is not expected to have the historical Release's hash.

## 发布检查 / Release checks

1. 记录 Git 提交、Python/依赖版本、测试结果及跳过原因。
2. 从可写文件夹启动新 EXE，核对图像导入、通道、定位、中心、拟合、XML 导出及正常关闭。
3. 保存文件大小与 SHA-256，说明哪些检查运行在源码、哪些运行在冻结 EXE。
4. 上传 Release 时明确区分软件验证与实机验证，不修改历史 EXE 的验证结论。
5. 保留依赖署名与许可；不把原始实验数据夹带到源码或附件中。

本仓库当前没有配置 GitHub Actions CI；上述检查由本地运行并记录。不要用未经运行的 CI 或硬件验证徽章。

## 问题反馈 / Reporting issues

在 [Issues](https://github.com/TianzeHu123/Calibration/issues) 中提供：

- 程序版本或 Git 提交、Windows/Python/Gwyddion 版本，EXE 或源码运行方式。
- 最短复现步骤、预期结果、实际错误文本。
- 输入格式、图像尺寸、通道、处理方式、定位参数、中心和模型。
- 可分享的最小合成示例；必要时附已脱敏的报告或截图。

报告可能包含本机路径和实验参数，上传前先检查内容。不要在问题、日志或截图中提交密码、访问令牌或无权分享的数据。

## 提交修改 / Pull requests

针对单个问题建立分支和 Pull Request。描述问题、最终行为、验证命令及结果；改变输入/输出或界面流程时同步更新对应说明。避免顺带改动无关代码和第三方源文件。

Prefer small PRs with a concrete before/after description and relevant validation. Keep observed points independent of fitted targets, retain export gates, and do not convert software checks into claims of physical accuracy.

项目整体许可尚未另行指定；第三方来源说明见 [Gwyddion 文档](stm_workbench/third_party/gwyddion/README.md)。
