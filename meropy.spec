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

# Code signing (macOS only).
#   - Default is None: PyInstaller leaves the linker's default ad-hoc
#     signatures in place. Do NOT force ad-hoc re-signing here (codesign_identity
#     = "-"): that enables library validation on the bootloader, which then
#     refuses to load the ad-hoc-signed bundled libpython and fails at launch
#     with "... have different Team IDs".
#   - Set MEROPY_CODESIGN_IDENTITY to a "Developer ID Application: ..." string
#     to sign with a real certificate. In that case we also attach the
#     entitlements below (disable-library-validation) so the hardened-runtime
#     process can still load the bundled dylibs. Notarize + staple afterward to
#     clear Gatekeeper on downloaded copies.
if sys.platform == "darwin":
    codesign_identity = os.environ.get("MEROPY_CODESIGN_IDENTITY") or None
    default_entitlements = os.path.join(REPO_ROOT, "assets", "meropy.entitlements")
    entitlements_file = os.environ.get("MEROPY_ENTITLEMENTS") or (
        default_entitlements if codesign_identity else None
    )
else:
    codesign_identity = None
    entitlements_file = None

plotly_datas, plotly_binaries, plotly_hiddenimports = collect_all("plotly")

# The bundled MEROPS cache is optional: without it the app downloads on first
# use. Resolve it from the repo root (not the CWD) so the build works from any
# directory, and only include it if it is the unified format that serves both
# scoring systems - a stale family-only pickle would silently ship a build
# where Samorodnitsky scoring has no data.
#
# Regenerate it with:  python scripts/build_merops_cache.py
merops_pkl = os.path.join(REPO_ROOT, "merops_data.pkl")
merops_datas = []
if os.path.exists(merops_pkl):
    import pickle

    with open(merops_pkl, "rb") as _f:
        _payload = pickle.load(_f)
    if isinstance(_payload, dict) and _payload.get("format") == "meroPy-merops-cache":
        merops_datas = [(merops_pkl, ".")]
        print(
            f"meropy.spec: bundling MEROPS cache "
            f"({len(_payload.get('family') or {})} families, "
            f"{len(_payload.get('protease') or {})} proteases)"
        )
    else:
        print(
            "meropy.spec: WARNING - merops_data.pkl is in the legacy format and "
            "will NOT be bundled. Run: python scripts/build_merops_cache.py"
        )
else:
    print("meropy.spec: no merops_data.pkl found; app will download on first use.")

datas = merops_datas + [
    ("assets/icon", "assets/icon"),  # bundled for the Tk window/taskbar icon
] + plotly_datas

binaries = plotly_binaries

hiddenimports = plotly_hiddenimports + [
    "PIL",
    "openpyxl",
    "bs4",
    # Target Protein tab: embedded matplotlib canvas and helper modules.
    "matplotlib.backends.backend_tkagg",
    "meropy_target_tab",
    "meropy_target",
    "meropy_sequences",
]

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
        codesign_identity=codesign_identity,
        entitlements_file=entitlements_file,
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
        codesign_identity=codesign_identity,
        entitlements_file=entitlements_file,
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
