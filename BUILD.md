# Building meroPy as a desktop app

We provide a Tkinter GUI (`meropy_gui.py`) packaged with PyInstaller
into a single double-click executable. To use the Build and use the GUI, you will need [Python3](https://www.python.org) installed in your machine. [Conda](https://anaconda.org/channels/anaconda/packages/conda/overview) is optional.

## The GUI for meroPy look like this

<p align="center">
<img src="https://github.com/41ison/meroPy/blob/main/figures/Screenshot_meropyGUI.png", width="700">
</p>

---

## Steps to build and use the meroPy app after downloading/cloning the repo

### Using Conda for managing the virtual environments (venv)

> [!NOTE]
> The advantage is the full control of the containerized Python and libraries versions.

1. Open your Conda terminal and create a dedicated environment for meroPy as follows:
```bash
conda create --name meropy python=3.11
```

2. Activate the meropy environment:
```bash
conda activate meroPy
```

Once activated, you will see (meropy) appear at the beginning of your terminal prompt.

3. Enter your working directory:
```bash
cd path/to/where/you/downloaded/meroPy-main
```

4. Install the requirements:
```bash
pip install -r requirements.txt
```

5. Build the meroPy app:
```bash
pyinstaller meropy.spec --noconfirm
```

### If you don't use Conda

> [!NOTE]
> If you don't use Conda and have installed the updated release of Python, you will need UV to install a downgraded version of Python in an virtual enviroment. Otherwise, you can install the specific Python version, that is 3.11.

1. Install uv
```bash
# for MacOS via homebrew - Open terminal and run:
brew install uv

# for Windows via PowerShell - Open PowerShell and run:
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"

# for Windows via Windows Package Manager - Open PowerShell and run:
winget install --id=astral-sh.uv
```

2. Run the following to instruct uv to automatically download Python 3.11 if you don't already have it and create a folder named meropy.
```bash
uv venv meropy --python 3.11
```

3. Install the requirements. No need to activate the venv. Replace the `path/to/requirements.txt` for your local path to the `meroPy-main/requirements.txt` file.
```bash
uv pip install -p meropy -r path/to/requirements.txt
```

4. Build the meroPy app. Replace the `path/to/meropy.spec` for your local path to the `meroPy-main/meropy.spec` file:
```bash
uv run -p meropy pyinstaller path/to/meropy.spec --noconfirm
```

The executable appears under `dist/` folder:

| OS      | Executable                |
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

A quick **Help** button in available in the panel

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
