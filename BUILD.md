# Building meroPy as a desktop app

We provide a Tkinter GUI (`meropy_gui.py`) packaged with PyInstaller into a single double-click executable. To use the Build and use the GUI, you will need [Python3](https://www.python.org) installed in your machine. [Conda](https://anaconda.org/channels/anaconda/packages/conda/overview) is optional.

## The GUI for meroPy look like this

<p align="center">
<img src="https://github.com/41ison/meroPy/blob/main/figures/Screenshot_meropyGUI.png", width="700">
</p>

<p align="center">
<img src="https://github.com/41ison/meroPy/blob/main/figures/Screenshot_meropyGUI_02.png", width="700">
</p>

---

## Steps to build and use the meroPy app after downloading/cloning the repo

### Using Conda for managing the virtual environments (venv)

> [!NOTE]
> The benefit is total control over Python versions and libraries within containers.

1. Open your Conda terminal and create a dedicated environment for meroPy as follows:
```bash
conda create --name meroPy python=3.11
```

2. Activate the meropy environment:
```bash
conda activate meroPy
```

Once activated, you will see (meroPy) appear at the beginning of your terminal prompt.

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
> If you do not use Conda and already have the latest version of Python installed, you will need `uv` to install an earlier version of Python in a virtual environment. Otherwise, you can install the specific Python version, which is 3.11.

1. Install `uv`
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

3. Install the requirements. No need to activate the `venv`. Replace the `path/to/requirements.txt` for your local path to the `meroPy-main/requirements.txt` file.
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

## macOS: "meroPy is damaged" or "cannot be opened" (Gatekeeper)

On macOS, apps that are downloaded (from GitHub, a browser, email, or AirDrop)
are tagged with a `com.apple.quarantine` flag. Because meroPy is not signed with
an Apple **Developer ID** certificate and notarized by Apple, Gatekeeper blocks
the first launch with a message such as *"meroPy is damaged and can't be
opened"* or *"cannot be opened because it is from an unidentified developer"*.

This is expected — the app is not actually damaged. Use **one** of the
workarounds below. (Building the app yourself from source does *not* add the
quarantine flag, so you only need this when running a copy someone sent or that
you downloaded.)

### Option 1 — Right-click → Open (no terminal needed)

1. In Finder, locate the `meroPy` app.
2. **Right-click** (or Control-click) it and choose **Open**.
3. In the dialog that appears, click **Open** again.

macOS remembers this choice, so you only do it once per machine. If the dialog
only offers a **Cancel/Move to Trash** button with no **Open**, use Option 2.

### Option 2 — Remove the quarantine flag from Terminal

Open **Terminal** and run (adjust the path to where the app actually lives):

```bash
xattr -dr com.apple.quarantine /path/to/meroPy
```

For example, if it is in your Downloads folder:

```bash
xattr -dr com.apple.quarantine ~/Downloads/meroPy
```

Then double-click the app as usual.

## Using the app: analysis parameters

The GUI exposes the same options as the CLI through widgets. Besides the
input file and output directory, users can adjust:

| Parameter | Default | Description |
|-----------|---------|-------------|
| Top N families per catalytic type | 4 | Families shown individually per catalytic type in the hierarchical Sankey diagram; the rest are grouped into a "[Catalytic Type] - Other" category. |
| Top N substrates to display | 25 | Maximum number of individual substrates shown in the visualizations; the remainder are folded into an "Other substrates" category. |
| Termini to analyze | Both | Restrict the analysis to N-terminal, C-terminal, or both termini. |
| Full-confidence observation count | 1000 | Observation count that maps to full confidence (weight = 1.0) using `min(1.0, log10(N + 1) / log10(full_confidence_n + 1))`. Lowering it trusts sparse families sooner at the cost of higher overfitting risk. |

A **Help** button in the controls row opens a single dialog that explains all of these parameters, and a **Reset** button restores the Full-confidence observation count to its recommended default.

The **Target Protein** tab (1-D cleavage-site map) is described in the README. It needs the per-site substrate table in `merops_data.pkl` (cache version 3); regenerate the bundled copy with `python scripts/build_merops_cache.py [Substrate_search.txt]` before packaging so the app works offline.

## Running the tests

```bash
pip install pytest
python -m pytest tests -q
```

The suite covers the MEROPS substrate parser and cache format, catalytic-type mapping, sequence retrieval (UniProt calls are mocked) and the Target Protein site model. The Tk GUI itself is not unit-tested.

## `--onefile` vs `--onedir`

`meropy.spec` builds `--onefile` by default (single binary, slower cold
start — PyInstaller unpacks to a temp dir on every launch). If startup
latency becomes an issue, open `meropy.spec` and set:

```python
onefile = False
```

then rebuild. This produces `dist/meroPy/` (a directory of files) with a
faster launch time, at the cost of a less "single-file" distribution.

## macOS: "Failed to load Python shared library ... different Team IDs"

If the built app crashes at launch with a message like:

```
Failed to load Python shared library '.../libpython3.11.dylib':
dlopen(...): ... not valid for use in process: mapping process and
mapped file (non-platform) have different Team IDs
```

the outer executable was signed with **library validation** enabled while the
bundled `libpython` (and other dylibs) are ad-hoc signed. A library-validated
process refuses to load libraries that aren't signed by the same identity.

Do **not** force ad-hoc re-signing in `meropy.spec` (`codesign_identity="-"`) —
that is what turns library validation on. Leaving `codesign_identity=None` (the
default) keeps the linker's plain ad-hoc signatures, which load fine. If you
sign with a real **Developer ID** (via `MEROPY_CODESIGN_IDENTITY`), the build
automatically attaches `assets/meropy.entitlements`, which sets
`com.apple.security.cs.disable-library-validation` so the hardened-runtime
process can still load the bundled libraries. Rebuild after any signing change:

```bash
pyinstaller meropy.spec --noconfirm
```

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


