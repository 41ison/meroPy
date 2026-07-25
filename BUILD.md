# Building meroPy as a desktop app

meroPy ships as a Tkinter GUI (`meropy_gui.py`) packaged with PyInstaller
into a single double-click executable per OS. No Conda/Python is required
on the end-user machine — the parsed MEROPS cache (`merops_data.pkl`, ~1.6 MB)
is bundled so the app runs fully offline.

## The GUI for meroPy

<p align="center">
<img src="https://github.com/41ison/meroPy/blob/main/figures/Screenshot_meropyGUI.png", width="700">
</p>

---

## Prerequisites

- Python 3.10+ matching the target OS/architecture (PyInstaller cannot
  cross-compile — build on macOS for macOS, Windows for Windows, Linux for
  Linux).
- `merops_data.pkl` present in the repo root. It's `.gitignore`d (it's a
  generated cache), so if you're building from a fresh clone, run the CLI
  once against any input file first to regenerate it:
  `python meroPy.py -i data/PXD001217.tsv`.
- **Build in a clean virtual environment scoped to `requirements.txt` —
  never in a shared/general-purpose environment (e.g. your conda `base`).**
  This is not optional. PyInstaller's static analysis imports *every*
  submodule it can find of packages like `plotly` and `pandas`, including
  ones meroPy never uses (e.g. `plotly.figure_factory`, which pulls in
  `pyarrow`). If that environment has numpy 2.x alongside other packages
  still compiled against numpy 1.x (`pyarrow`, `scikit-image`, ...) —
  common in a large, long-lived conda base env — you'll hit binary
  incompatibility errors during the build, PyInstaller hook mismatches
  (e.g. a `rapidfuzz` hook warning), and even conda's own solver can break
  if `pip` upgrades a package conda relies on internally.

  ```bash
  python3 -m venv .venv
  source .venv/bin/activate        # .venv\Scripts\activate on Windows
  pip install --upgrade pip
  pip install -r requirements.txt
  pyinstaller meropy.spec --noconfirm
  ```

  If you don't have a plain `python3` outside conda, use
  `conda create -n meropy-build python=3.11 && conda activate meropy-build`
  and `pip install -r requirements.txt` inside that *dedicated* env — just
  don't build from `base` or any environment with unrelated heavy packages
  installed.

## Build steps

```bash
pip install -r requirements.txt
pyinstaller meropy.spec --noconfirm
```

The artifact appears under `dist/`:

| OS      | Artifact                |
|---------|--------------------------|
| macOS   | `dist/meroPy` (or `.app` if built with `--windowed` app bundle conventions) |
| Windows | `dist/meroPy.exe`        |
| Linux   | `dist/meroPy` (ELF binary) |

## Using the app: analysis parameters

The GUI exposes the same options as the CLI through widgets. Besides the
input file and output directory, users can adjust:

| Parameter | Default | Description |
|-----------|---------|-------------|
| Top N families per catalytic type | 4 | Families shown individually per catalytic type in the hierarchical Sankey diagram; the rest are grouped into a "[Catalytic Type] - Other" category. |
| Top N substrates to display | 25 | Maximum number of individual substrates shown in the visualizations; the remainder are folded into an "Other substrates" category. |
| Termini to analyze | Both | Restrict the analysis to N-terminal, C-terminal, or both termini. |
| Full-confidence observation count | 1000 | Observation count mapping to full confidence (weight = 1.0). A **Reset** button restores the recommended default. |

A single **Help** button in the controls row (next to *Open output folder*)
opens one dialog documenting all of these parameters, so end users get the
guidance without needing the README.

## `--onefile` vs `--onedir`

`meropy.spec` builds `--onefile` by default (single binary, slower cold
start — PyInstaller unpacks to a temp dir on every launch). If startup
latency becomes an issue, open `meropy.spec` and set:

```python
onefile = False
```

then rebuild. This produces `dist/meroPy/` (a directory of files) with a
faster launch time, at the cost of a less "single-file" distribution.

## Per-OS notes

### macOS
- Unsigned builds trigger Gatekeeper. Users must right-click → **Open** the
  first time, or run:
  ```bash
  xattr -d com.apple.quarantine dist/meroPy
  ```
- For a polished release, codesign with a Developer ID certificate and
  notarize via `xcrun notarytool` — not required for local/internal use.

### Windows
- Unsigned `.exe` files trigger SmartScreen ("Windows protected your PC").
  Users can click **More info → Run anyway**.
- For a polished release, sign the binary with an Authenticode certificate.

### Linux
- Build on the oldest glibc version you need to support, for broadest
  compatibility (older glibc binaries run on newer systems, not vice versa).

## Cross-platform builds without owning all three OSes

See `.github/workflows/build.yml` for a GitHub Actions matrix
(`macos-latest`, `windows-latest`, `ubuntu-latest`) that builds and uploads
all three artifacts automatically.

## Verifying a build (smoke test)

After building, sanity-check the frozen binary **from a machine/directory
without Python installed**, or at least a different working directory:

1. Launch the executable; confirm the GUI window opens.
2. Pick a small input file (e.g. `data/PXD001217.tsv`), leave defaults, click
   **Run analysis**.
3. Confirm:
   - The MEROPS `.pkl` loads from the bundle (no network request — check by
     disabling networking).
   - Log output streams into the log pane.
   - The output directory contains the Sankey HTML/PNGs, chord diagrams,
     summary-statistics plots, and CSV/TSV files.
   - If Kaleido's Chromium helper is missing/broken, the app should log a
     warning and still write the HTML Sankey (PNG export degrades
     gracefully rather than crashing the run).
4. Click **Open output folder** and confirm it opens the correct directory.

## App icon

`assets/icon/` contains the generated app icon (a peptide chain with a gap
at the scissile bond, colored with meroPy's own catalytic-type palette):

- `icon.icns` — embedded in the macOS build
- `icon.ico` — embedded in the Windows build
- `icon_*.png` — bundled alongside the app and used by `meropy_gui.py` at
  runtime to set the window/taskbar icon (via `iconbitmap`/`iconphoto`)

`meropy.spec` picks the right file automatically based on `sys.platform`
and bundles the whole `assets/icon/` folder as data. Linux doesn't support
an embedded executable icon via PyInstaller; if you package a `.desktop`
file for Linux, point its `Icon=` at one of the bundled PNGs (e.g.
`icon_256.png`).

To regenerate or tweak the icon design, edit and re-run:

```bash
python scripts/generate_icon.py
```

This rewrites everything in `assets/icon/` (master PNG, per-size PNGs,
`.ico`, `.icns`) from the vector-style drawing code in the script — no
external image editor needed. On macOS, `.icns` is built with `iconutil`
if available (native format); otherwise Pillow's ICNS writer is used as a
fallback.

## Noise you can ignore during the build

Even in a clean environment, PyInstaller's `collect_all("plotly")` probes
plotly's *optional* dependencies (`plotly.figure_factory` pulls in
`pandas`→`pyarrow`; plotly's `optional_imports` also probes `skimage`).
meroPy never imports these paths. If a numpy-ABI mismatch or
`ImportError`/`ValueError` for `pyarrow`/`skimage` appears during the
*analysis* phase (before `Building PYZ`/`Building EXE`), it's PyInstaller's
hook-time introspection failing to import an optional module it was only
checking for — not a build failure. Confirm the build actually completed
(`dist/meroPy` exists) and smoke-test the binary directly before worrying
about these messages.

## Known packaging risk: kaleido

Kaleido bundles a Chromium helper binary used for static PNG export from
Plotly figures. PyInstaller's static import analysis frequently misses its
data files, which is why `meropy.spec` explicitly uses
`collect_all("kaleido")`. If PNG export still fails in a frozen build:

- Confirm `dist/meroPy/_internal/kaleido` (onedir) or the temp extraction
  dir (onefile, visible with `console=True` for debugging) contains
  Kaleido's `executable/` subfolder.
- As a fallback, the app degrades gracefully: a failed `write_image` call
  logs a warning and the run continues, so a Sankey diagram is always
  available at least as HTML.
