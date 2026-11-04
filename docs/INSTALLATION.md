# Installation and troubleshooting

[Home](../README.md) · [中文](../README.zh-CN.md) · [User guide](USER_GUIDE.md)

## 1. Run the Windows executable

Download these files from the [latest Release](https://github.com/TianzeHu123/Calibration/releases/latest):

- `STM_Calib_PicoLITH_2D_Auto.exe`: the main application; Python is not required.
- `STM_Auto_Quickstart.txt`: the Chinese/English quickstart supplied with the existing build.
- `SHA256SUMS.txt`: file checksums.

This repository is private, so sign in to an account with repository access. Place the EXE in a writable folder, such as an application folder you create yourself. The one-file application extracts runtime resources in the current working directory and removes them after a normal exit. Do not launch it directly from inside an archive.

Verify the hash in PowerShell from the download folder:

```powershell
Get-FileHash -LiteralPath .\STM_Calib_PicoLITH_2D_Auto.exe -Algorithm SHA256
```

Build dated 2026-10-15: 74,365,478 bytes; SHA-256:

```text
29202522c6945219e78d48c504b2aec3b07d203753e20a21d2d52b9b5b031118
```

This checksum applies only to the existing build, not to any EXE you rebuild later.

## 2. Run from source

The verified environment is Windows with 64-bit Python 3.12.14. Use a standalone Python 3.12 installation with Tcl/Tk. The source uses Python 3.10+ syntax, but the availability of the pinned dependencies must be checked separately for other Python versions. Newer versions are not guaranteed to work and are not covered by this validation.

Download and extract the source using GitHub's **Code → Download ZIP**, or clone it from an environment with GitHub access configured:

```powershell
git clone https://github.com/TianzeHu123/Calibration.git
cd Calibration
py -3.12 -m venv ._stm_calib_env
.\._stm_calib_env\Scripts\python.exe -m pip install -r requirements.txt
.\._stm_calib_env\Scripts\python.exe -c "import sys, tkinter; print(sys.executable)"
.\._stm_calib_env\Scripts\python.exe STM_PICOLITH_Calibration_Exe_GUI.py
```

No environment activation is needed; the commands explicitly use the project interpreter. Do not use or modify Blender's bundled Python. If the `py` launcher is unavailable, replace `py -3.12` in the environment creation command with the full path to your standalone Python interpreter.

## 3. Gwyddion processing

Reading supported files and selecting **Raw data (no processing)** do not require Gwyddion DLLs. Plane subtraction, line processing and scar repair require a local **64-bit Gwyddion** installation that matches the Python / EXE architecture. Gwyddion DLLs are not bundled; raw mode remains available without them.

Automatic discovery includes `C:\Program Files\Gwyddion` and `D:\Program Files\Gwyddion`. For another location, set the installation directory or its `bin` directory in the same PowerShell session before launching the application:

```powershell
$env:GWYDDION_HOME = 'C:\Program Files\Gwyddion'
.\._stm_calib_env\Scripts\python.exe STM_PICOLITH_Calibration_Exe_GUI.py
```

For the EXE, likewise set the variable first and launch the executable from that session. Processing reports record the actual library path and version. See the [third-party notes](../stm_workbench/third_party/gwyddion/README.md) for algorithm provenance.

## 4. Troubleshooting

| Symptom | Action |
| --- | --- |
| The Release shows 404 or cannot be downloaded | Sign in to an account with repository access. Private assets cannot be downloaded anonymously. |
| `py` / Python cannot be found | Install standalone Python 3.12 or specify its full path. |
| Tkinter cannot be imported | Use a Python installation with Tcl/Tk, then create the project environment. |
| The EXE reports Tcl / `init.tcl` or extraction errors | Move it to a writable folder and launch it from there. Check that you are using the current Auto version. |
| Gwyddion libraries fail to load | Check the installation path, 64-bit architecture match and `GWYDDION_HOME`; use **Raw data (no processing)** temporarily. |
| Gwyddion reports missing pixels | The current three-step process requires complete, finite data. Inspect valid pixels in raw mode. Do not treat filled values as measurements. |
| A multipage TIFF cannot be imported | Export the required page as a separate TIFF / PNG. |
| The wrong image channel is selected | Automatic selection favors height/topography. Explicitly select the intended Current, Trace or Retrace channel. |
| Calibration has too few inliers or ambiguous periodic matches | Review the center, candidates, parameters and numbering in the [user guide](USER_GUIDE.md) before changing tolerance. |
| Compensated XML cannot be exported | Check bounds, collisions after integer rounding, the model and spatial coverage. You can explicitly reduce the actual target size. |
| An old virtual environment stops working after moving the folder | Virtual environments usually depend on the original interpreter location. Keep the old environment and create a fresh source checkout and project environment. |

For testing, builds and version records, see [CONTRIBUTING.md](../CONTRIBUTING.md) and [VALIDATION.md](VALIDATION.md).
