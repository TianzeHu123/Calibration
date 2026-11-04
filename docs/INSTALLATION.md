# 安装与排错 / Installation and troubleshooting

[中文首页](../README.md) · [English](../README.en.md) · [操作指南](USER_GUIDE.md)

## 1. 使用 Windows EXE / Run the executable

从 [最新 Release](https://github.com/TianzeHu123/Calibration/releases/latest) 下载：

- `STM_Calib_PicoLITH_2D_Auto.exe`：主程序，运行无需 Python。
- `STM_Auto_Quickstart.txt`：随既有构建提供的中英快速说明。
- `SHA256SUMS.txt`：文件校验值。

仓库是私有的，需登录有权限的账号。将 EXE 放到可写目录，例如自己创建的应用文件夹；程序按当前启动目录解包临时资源。正常关闭后临时资源会清理。不要直接从压缩包内启动。

Sign in to an account with repository access, download the EXE, and run it from a writable folder. Python is not required. The one-file application extracts runtime resources in the current working directory.

在下载目录用 PowerShell 核对哈希 / Verify in PowerShell:

```powershell
Get-FileHash -LiteralPath .\STM_Calib_PicoLITH_2D_Auto.exe -Algorithm SHA256
```

2026-10-15 构建：74,365,478 bytes；SHA-256：

```text
29202522c6945219e78d48c504b2aec3b07d203753e20a21d2d52b9b5b031118
```

校验值只适用于这个既有构建，不代表之后自行重新打包的 EXE。

## 2. 从源码运行 / Run from source

已验证环境为 Windows、64 位 Python 3.12.14。推荐独立 Python 3.12 并包含 Tcl/Tk。源码使用 Python 3.10+ 语法，但依赖锁定版本的可安装性需另行核对，不保证所有更新 Python 版本可用。

The verified environment is Windows with 64-bit Python 3.12.14. Use a standalone Python 3.12 installation with Tcl/Tk. Other versions are not covered by this validation.

通过 GitHub 的 **Code → Download ZIP** 下载并解压源码，或在已配置 GitHub 访问权限的环境克隆：

```powershell
git clone https://github.com/TianzeHu123/Calibration.git
cd Calibration
py -3.12 -m venv ._stm_calib_env
.\._stm_calib_env\Scripts\python.exe -m pip install -r requirements.txt
.\._stm_calib_env\Scripts\python.exe -c "import sys, tkinter; print(sys.executable)"
.\._stm_calib_env\Scripts\python.exe STM_PICOLITH_Calibration_Exe_GUI.py
```

无需激活环境；以上命令明确使用项目 Python。不要使用或修改 Blender 自带 Python。若没有 `py` 启动器，可用独立 Python 的完整路径替换第一条创建环境命令中的 `py -3.12`。

No environment activation is needed. Use the project interpreter explicitly. Do not use or modify Blender's bundled Python.

## 3. Gwyddion 处理依赖 / Gwyddion processing

读取受支持文件和使用“原始数据（不处理）”不需要 Gwyddion DLL。选择平面、逐行或划痕处理流程时需要安装 **64 位 Gwyddion**，与 Python / EXE 位数一致。

Gwyddion DLLs are not bundled. Native processing requires a matching 64-bit local installation. Raw mode remains available without it.

自动查找包括 `C:\Program Files\Gwyddion` 和 `D:\Program Files\Gwyddion`。其他位置可在同一个 PowerShell 会话设置安装目录或 `bin` 目录后启动：

```powershell
$env:GWYDDION_HOME = 'C:\Program Files\Gwyddion'
.\._stm_calib_env\Scripts\python.exe STM_PICOLITH_Calibration_Exe_GUI.py
```

运行 EXE 时同样先设置变量，再从该会话启动 EXE。处理报告会记录实际加载的库路径与版本。算法来源见 [第三方说明](../stm_workbench/third_party/gwyddion/README.md)。

## 4. 常见问题 / Troubleshooting

| 现象 / Symptom | 处理 / Action |
| --- | --- |
| Release 显示 404 或无法下载 | 确认已登录有仓库权限的账号；私有附件不支持匿名下载。Check repository access. |
| `py` / Python 找不到 | 安装独立 Python 3.12 或指定其完整路径。Use a standalone interpreter. |
| 无法导入 Tkinter | 使用带 Tcl/Tk 的 Python 安装，再创建项目环境。Use Python with Tcl/Tk. |
| EXE 报 Tcl / `init.tcl` 或解包错误 | 移到有写权限的目录，从该目录启动；核对是否使用了当前 Auto 版。Use a writable launch directory. |
| Gwyddion 库加载失败 | 检查安装路径、64 位匹配和 `GWYDDION_HOME`；暂用原始数据模式。Check the library setup or select Raw. |
| Gwyddion 提示缺失像素 | 当前三步流程要求完整有限数据；使用原始数据模式检查有效像素。Do not treat filled values as measurements. |
| 多页 TIFF 无法导入 | 将需要的一页单独导出为 TIFF / PNG。Export one frame. |
| 图像通道不对 | 自动选择优先高度/形貌；手动选择 Current、Trace 或 Retrace。Select the intended channel explicitly. |
| 标定内点不足、周期歧义 | 按 [操作指南](USER_GUIDE.md) 核查中心、候选、参数与编号。Review matching before changing tolerance. |
| 补偿 XML 无法导出 | 检查越界、取整重合、模型与空间覆盖；可显式缩小实际目标。Inspect export blockers. |
| 移动文件夹后旧虚拟环境无法运行 | 虚拟环境通常依赖原解释器位置；保留旧环境，另建干净源码目录和项目环境。Recreate in a fresh checkout. |

测试、构建及版本记录见 [CONTRIBUTING.md](../CONTRIBUTING.md) 与 [VALIDATION.md](VALIDATION.md)。
