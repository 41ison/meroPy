# -*- mode: python ; coding: utf-8 -*-
"""
PyInstaller build spec for meroPy.

Build with:
    pyinstaller meropy.spec --noconfirm

Produces a single-file, windowed (no console) executable per OS:
    dist/meroPy(.exe)        (macOS / Linux / Windows)

To build a --onedir bundle instead (faster startup, more files on disk),
change `onefile=True` below to `onefile=False`; PyInstaller will then emit
dist/meroPy/ as a directory instead of a single binary.
"""

import os
import sys

from PyInstaller.utils.hooks import collect_all

onefile = True  # flip to False for a --onedir build (faster cold start)

block_cipher = None

# `SPEC` is injected by PyInstaller and points at this .spec file, so icon
# resolution works regardless of the current working directory.
REPO_ROOT = os.path.dirname(os.path.abspath(SPEC))
ICON_DIR = os.path.join(REPO_ROOT, "assets", "icon")

if sys.platform == "darwin":
    icon_file = os.path.join(ICON_DIR, "icon.icns")
elif sys.platform.startswith("win"):
    icon_file = os.path.join(ICON_DIR, "icon.ico")
else:
    # PyInstaller's EXE `icon=` isn't used on Linux; window managers pick up
    # icons from the .desktop file / PNG instead (see BUILD.md).
    icon_file = None

# kaleido bundles a Chromium helper binary + data files that PyInstaller's
# static analysis frequently misses; collect_all is the reliable fix.
kaleido_datas, kaleido_binaries, kaleido_hiddenimports = collect_all("kaleido")
plotly_datas, plotly_binaries, plotly_hiddenimports = collect_all("plotly")

datas = [
    ("merops_data.pkl", "."),
    ("assets/icon", "assets/icon"),  # bundled for the Tk window/taskbar icon
] + kaleido_datas + plotly_datas

binaries = kaleido_binaries + plotly_binaries

hiddenimports = (
    kaleido_hiddenimports
    + plotly_hiddenimports
    + [
        "PIL",
        "openpyxl",
        "bs4",
    ]
)

# Explicitly excluded so that, even if the build environment happens to
# have these installed (e.g. a shared/general-purpose env rather than a
# clean venv scoped to requirements.txt), PyInstaller never pulls them in.
# meroPy does not use any of these; some (pyarrow, scikit-image) are common
# sources of numpy-ABI binary-incompatibility errors during the build if
# they were compiled against a different numpy version than the one active
# in the build environment.
excludes = [
    "pyarrow",
    "skimage",
    "scikit-image",
    "PyQt5",
    "PySide2",
    "PySide6",
    "sqlalchemy",
    "astropy",
    "tifffile",
    "panel",
    "pyviz_comms",
    "altair",
    "notebook",
    "nbconvert",
    "streamlit",
    "IPython",
    "jupyter",
]

a = Analysis(
    ["meropy_gui.py"],
    pathex=[],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=excludes,
    noarchive=False,
    cipher=block_cipher,
)

pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

if onefile:
    exe = EXE(
        pyz,
        a.scripts,
        a.binaries,
        a.zipfiles,
        a.datas,
        [],
        name="meroPy",
        debug=False,
        bootloader_ignore_signals=False,
        strip=False,
        upx=False,
        upx_exclude=[],
        runtime_tmpdir=None,
        console=False,  # GUI app: no terminal window. Set True to debug.
        disable_windowed_traceback=False,
        argv_emulation=False,
        target_arch=None,
        codesign_identity=None,
        entitlements_file=None,
        icon=icon_file,
    )
else:
    exe = EXE(
        pyz,
        a.scripts,
        [],
        exclude_binaries=True,
        name="meroPy",
        debug=False,
        bootloader_ignore_signals=False,
        strip=False,
        upx=False,
        console=False,
        disable_windowed_traceback=False,
        argv_emulation=False,
        target_arch=None,
        codesign_identity=None,
        entitlements_file=None,
        icon=icon_file,
    )
    coll = COLLECT(
        exe,
        a.binaries,
        a.zipfiles,
        a.datas,
        strip=False,
        upx=False,
        upx_exclude=[],
        name="meroPy",
    )
