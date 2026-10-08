"""
meroPy desktop GUI

A Tkinter front-end for meroPy.run_analysis(), replacing the CLI's
argparse + blocking input() prompts with widgets. This module (not
meroPy.py) is the PyInstaller entry point for the packaged app.

Author: Alison FA Chaves
"""

import datetime
import multiprocessing
import os
import queue
import subprocess
import sys
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import meroPy
from meropy_target_tab import TargetProteinTab


APP_TITLE = "meroPy"
DEFAULT_OUTPUT_DIR = "merops_output"

TOP_FAMILIES_INFO = (
    "Controls how many protease families are shown individually for "
    "each catalytic type (Aspartic, Cysteine, Serine, Metallo, "
    "Threonine) in the hierarchical Sankey diagram.\n\n"
    "Families are ranked by frequency within each catalytic type; "
    "only the top N are shown individually, and the remaining "
    'families are grouped into a "[Catalytic Type] - Other" '
    "category.\n\n"
    "Default: 4"
)

TOP_SUBSTRATES_INFO = (
    "Controls the maximum number of individual substrates shown in "
    "visualizations (Sankey diagrams, chord diagrams, and summary "
    "plots).\n\n"
    "Substrates are ranked by cleavage count; only the top N are "
    "shown with individual labels, so the diagrams stay readable. "
    'All remaining substrates are aggregated into an "Other '
    'substrates" category.\n\n'
    "Default: 25"
)

FULL_CONFIDENCE_INFO = (
    "Calculate a weight based on the number of known substrates "
    "(observations). Penalizes families with very few observations "
    "to prevent overfitting to sparse data.\n\n"
    "Weight = min(1.0, log10(N + 1) / log10(full_confidence_n + 1))\n\n"
    '"full_confidence_n" is the observation count that maps to full '
    "confidence (weight = 1.0). It is user-controllable; 1000 is the "
    "recommended default and filters out small, study-specific "
    "families. Lowering it (e.g. 100) trusts sparse families sooner "
    "at the cost of a higher overfitting risk.\n\n"
    "With the recommended default of 1000:\n"
    "- N = 10 -> 1/3 = 0.33\n"
    "- N = 100 -> 2/3 = 0.66\n"
    "- N = 1000 -> 3/3 = 1.0"
)

SCORING_SYSTEM_INFO = (
    "Selects how a protease is assigned to each detected cleavage. The "
    'termini setting ("Both", "N-terminal", "C-terminal") applies to '
    "both systems and stays mandatory.\n\n"
    "meroPy (default)\n"
    "Frequency-based scoring that assigns a protease FAMILY (e.g. S01) "
    "to each cleavage. For every family it compares the observed "
    "P4-P4' motif to the MEROPS residue frequencies at each position "
    "(P1 and P1' weighted most), damps sparse families with the "
    "full-confidence weight above, and assigns the highest-scoring "
    "family. Every cleavage receives a family.\n\n"
    "Samorodnitsky (adapted)\n"
    "A z-score method adapted from Samorodnitsky et al. 2024 "
    "(doi:10.1186/s12931-024-02933-9) that assigns a SPECIFIC protease "
    "(the full MEROPS peptidase code, e.g. S01.072) rather than a "
    "family. For each specific protease and motif position it computes "
    "z = (x - mu) / sigma, where x is the number of MEROPS substrates "
    "with the observed amino acid at that position and mu / sigma are "
    "the mean and standard deviation of the per-amino-acid substrate "
    "counts at that position. A cleavage's z-score for a protease is "
    "the sum of these per-position z-scores; each cleavage is assigned "
    "to the protease with the highest z-score (its most likely "
    "origin).\n\n"
    "How it differs from the original method: the paper gates "
    "assignment on a per-protease outlier test (a cleavage is assigned "
    "to a protease only if its z-score exceeds Q3 + 1.5 x IQR of that "
    "protease's z-scores), producing a many-to-many map suited to "
    "complex protease mixtures. In testing, that gate over-claimed and "
    "failed to isolate the responsible protease, so this adapted "
    "version instead assigns each cleavage to its single best-matching "
    "protease and keeps the Q3 + 1.5 x IQR outlier test only as a "
    'confidence flag ("assignment_is_outlier") in the results table. '
    "The full-confidence observation count does not apply to this "
    "system and is disabled when it is selected.\n\n"
    'Requires the raw MEROPS substrate file; use "Update MEROPS '
    'data" if prompted.'
)


class MeropyGUI(tk.Tk):
    def __init__(self):
        super().__init__()

        self.title(APP_TITLE)
        self.geometry("1000x780")
        self.minsize(760, 640)

        self.log_queue = queue.Queue()
        self.worker_thread = None
        self.output_dir_result = None
        self.last_results_df = None

        self._set_app_icon()

        # Tabs: the original analysis form lives unchanged in the first tab;
        # the Target Protein map is the second.
        self.notebook = ttk.Notebook(self)
        self.notebook.pack(fill="both", expand=True)
        self.analysis_tab = ttk.Frame(self.notebook)
        self.notebook.add(self.analysis_tab, text="Analysis")
        self._build_widgets()
        self.target_tab = TargetProteinTab(self.notebook, app=self)
        self.notebook.add(self.target_tab, text="Target Protein")

        self.status_var = tk.StringVar(value="Ready.")
        ttk.Label(self, textvariable=self.status_var, anchor="w").pack(
            fill="x", padx=8, pady=(0, 6)
        )

        self.after(100, self._poll_log_queue)

    def _set_app_icon(self):
        """
        Set the window/taskbar icon. Any failure here
        (missing asset, platform quirk) is swallowed so it never blocks
        the app from starting.
        """
        try:
            if sys.platform.startswith("win"):
                ico_path = meroPy.resource_path(
                    os.path.join("assets", "icon", "icon.ico")
                )
                if os.path.exists(ico_path):
                    self.iconbitmap(default=ico_path)
                    return

            png_path = meroPy.resource_path(
                os.path.join("assets", "icon", "icon_256.png")
            )
            if os.path.exists(png_path):
                self._icon_image = tk.PhotoImage(file=png_path)
                self.iconphoto(True, self._icon_image)
        except Exception:
            pass

    # ========================= Layout =========================
    def _build_widgets(self):
        pad = {"padx": 8, "pady": 6}

        parent = self.analysis_tab
        form = ttk.Frame(parent)
        form.pack(fill="x", **pad)
        form.columnconfigure(1, weight=1)

        ttk.Label(form, text="Input file:").grid(row=0, column=0, sticky="w")
        self.input_var = tk.StringVar()
        ttk.Entry(form, textvariable=self.input_var, state="readonly").grid(
            row=0, column=1, sticky="ew", padx=(4, 4)
        )
        ttk.Button(form, text="Browse…", command=self._browse_input).grid(
            row=0, column=2
        )

        ttk.Label(form, text="Output directory:").grid(row=1, column=0, sticky="w")
        self.output_var = tk.StringVar(value=DEFAULT_OUTPUT_DIR)
        ttk.Entry(form, textvariable=self.output_var).grid(
            row=1, column=1, sticky="ew", padx=(4, 4)
        )
        ttk.Button(form, text="Browse…", command=self._browse_output).grid(
            row=1, column=2
        )

        ttk.Label(form, text="Top N families per catalytic type:").grid(
            row=2, column=0, sticky="w"
        )
        tf_frame = ttk.Frame(form)
        tf_frame.grid(row=2, column=1, sticky="w")
        self.top_families_var = tk.IntVar(value=4)
        ttk.Spinbox(
            tf_frame, from_=1, to=999, textvariable=self.top_families_var, width=8
        ).pack(side="left")

        ttk.Label(form, text="Top N substrates to display:").grid(
            row=3, column=0, sticky="w"
        )
        ts_frame = ttk.Frame(form)
        ts_frame.grid(row=3, column=1, sticky="w")
        self.top_substrates_var = tk.IntVar(value=25)
        ttk.Spinbox(
            ts_frame, from_=1, to=999, textvariable=self.top_substrates_var, width=8
        ).pack(side="left")

        ttk.Label(form, text="Scoring system:").grid(row=4, column=0, sticky="w")
        scoring_frame = ttk.Frame(form)
        scoring_frame.grid(row=4, column=1, sticky="w")
        self.scoring_var = tk.StringVar(value="meropy")
        ttk.Radiobutton(
            scoring_frame,
            text="meroPy",
            variable=self.scoring_var,
            value="meropy",
            command=self._on_scoring_change,
        ).pack(side="left")
        ttk.Radiobutton(
            scoring_frame,
            text="Samorodnitsky",
            variable=self.scoring_var,
            value="samorodnitsky",
            command=self._on_scoring_change,
        ).pack(side="left")

        ttk.Label(form, text="Termini to analyze:").grid(row=5, column=0, sticky="w")
        termini_frame = ttk.Frame(form)
        termini_frame.grid(row=5, column=1, sticky="w")
        self.termini_var = tk.StringVar(value="both")
        ttk.Radiobutton(
            termini_frame, text="Both", variable=self.termini_var, value="both"
        ).pack(side="left")
        ttk.Radiobutton(
            termini_frame, text="N-terminal", variable=self.termini_var, value="N"
        ).pack(side="left")
        ttk.Radiobutton(
            termini_frame, text="C-terminal", variable=self.termini_var, value="C"
        ).pack(side="left")

        self.full_confidence_label = ttk.Label(
            form, text="Full-confidence observation count:"
        )
        self.full_confidence_label.grid(row=6, column=0, sticky="w")
        fc_frame = ttk.Frame(form)
        fc_frame.grid(row=6, column=1, sticky="w")
        self.full_confidence_var = tk.IntVar(value=1000)
        self.full_confidence_spin = ttk.Spinbox(
            fc_frame,
            from_=1,
            to=100000,
            increment=100,
            textvariable=self.full_confidence_var,
            width=10,
        )
        self.full_confidence_spin.pack(side="left")
        ttk.Label(fc_frame, text="(Recommended: 1000)").pack(side="left", padx=(6, 6))
        self.full_confidence_reset_btn = ttk.Button(
            fc_frame, text="Reset", command=self._reset_full_confidence, width=6
        )
        self.full_confidence_reset_btn.pack(side="left")

        merops_frame = ttk.Frame(form)
        merops_frame.grid(row=7, column=0, columnspan=3, sticky="ew", pady=(8, 0))
        ttk.Label(merops_frame, text="MEROPS data:").pack(side="left")
        self.merops_status_var = tk.StringVar(value="")
        ttk.Label(merops_frame, textvariable=self.merops_status_var).pack(
            side="left", padx=(4, 8)
        )
        self.update_merops_button = ttk.Button(
            merops_frame,
            text="Update MEROPS data",
            command=self._on_update_merops,
        )
        self.update_merops_button.pack(side="left")
        self._refresh_merops_status()

        # Set the initial enabled/disabled state of the meroPy-only controls.
        self._on_scoring_change()

        controls = ttk.Frame(parent)
        controls.pack(fill="x", **pad)
        self.run_button = ttk.Button(
            controls, text="Run analysis", command=self._on_run
        )
        self.run_button.pack(side="left")
        self.open_output_button = ttk.Button(
            controls,
            text="Open output folder",
            command=self._open_output_folder,
            state="disabled",
        )
        self.open_output_button.pack(side="left", padx=(8, 0))
        ttk.Button(controls, text="Help", command=self._show_help).pack(
            side="left", padx=(8, 0)
        )

        self.progress = ttk.Progressbar(controls, mode="indeterminate", length=200)
        self.progress.pack(side="right")

        log_frame = ttk.Frame(parent)
        log_frame.pack(fill="both", expand=True, **pad)
        ttk.Label(log_frame, text="Log:").pack(anchor="w")

        text_frame = ttk.Frame(log_frame)
        text_frame.pack(fill="both", expand=True)
        self.log_text = tk.Text(text_frame, wrap="word", state="disabled")
        scrollbar = ttk.Scrollbar(
            text_frame, orient="vertical", command=self.log_text.yview
        )
        self.log_text.configure(yscrollcommand=scrollbar.set)
        self.log_text.pack(side="left", fill="both", expand=True)
        scrollbar.pack(side="right", fill="y")

    def _on_scoring_change(self):
        """Enable meroPy-score-only controls only when meroPy scoring is chosen.

        The full-confidence observation count applies solely to the meroPy
        frequency-based weighting; it has no effect on the Samorodnitsky
        z-score + IQR method, so those widgets are disabled in that mode.
        Termini selection stays enabled for both systems.
        """
        state = "normal" if self.scoring_var.get() == "meropy" else "disabled"
        self.full_confidence_label.configure(state=state)
        self.full_confidence_spin.configure(state=state)
        self.full_confidence_reset_btn.configure(state=state)

    # ========================= File dialogs =========================
    def _browse_input(self):
        path = filedialog.askopenfilename(
            title="Select proteomics data file",
            filetypes=[
                ("Supported files", "*.tsv *.csv *.txt *.xlsx"),
                ("All files", "*.*"),
            ],
        )
        if path:
            self.input_var.set(path)

    def _browse_output(self):
        path = filedialog.askdirectory(title="Select output directory")
        if path:
            self.output_var.set(path)

    def _open_output_folder(self):
        if not self.output_dir_result:
            return
        path = os.path.abspath(self.output_dir_result)
        if sys.platform == "darwin":
            subprocess.run(["open", path])
        elif sys.platform.startswith("win"):
            os.startfile(path)  # noqa: S606 (Windows-only)
        else:
            subprocess.run(["xdg-open", path])

    # ========================= Parameter helpers =========================
    def _show_help(self):
        """Show a single dialog explaining all parameter fields."""
        message = (
            "Scoring system\n"
            f"{SCORING_SYSTEM_INFO}\n\n"
            "----------------------------------------\n\n"
            "Top N families per catalytic type\n"
            f"{TOP_FAMILIES_INFO}\n\n"
            "----------------------------------------\n\n"
            "Top N substrates to display\n"
            f"{TOP_SUBSTRATES_INFO}\n\n"
            "----------------------------------------\n\n"
            "Full-confidence observation count\n"
            f"{FULL_CONFIDENCE_INFO}"
        )

        dialog = tk.Toplevel(self)
        dialog.title("meroPy — Parameter help")
        dialog.transient(self)

        width = 600
        height = dialog.winfo_screenheight() // 2
        self.update_idletasks()
        x = self.winfo_rootx() + (self.winfo_width() - width) // 2
        y = self.winfo_rooty() + (self.winfo_height() - height) // 2
        dialog.geometry(f"{width}x{height}+{max(x, 0)}+{max(y, 0)}")
        dialog.minsize(400, 300)
        dialog.resizable(True, True)

        text_frame = ttk.Frame(dialog)
        text_frame.pack(fill="both", expand=True, padx=8, pady=8)
        text = tk.Text(text_frame, wrap="word")
        scrollbar = ttk.Scrollbar(text_frame, orient="vertical", command=text.yview)
        text.configure(yscrollcommand=scrollbar.set)
        text.pack(side="left", fill="both", expand=True)
        scrollbar.pack(side="right", fill="y")

        text.insert("1.0", message)
        text.configure(state="disabled")

        ttk.Button(dialog, text="Close", command=dialog.destroy).pack(pady=(0, 8))

    def _reset_full_confidence(self):
        self.full_confidence_var.set(1000)

    # ========================= MEROPS data =========================
    def _refresh_merops_status(self):
        try:
            status = meroPy.merops_cache_status()
        except Exception:
            self.merops_status_var.set("status unknown")
            return

        if status.get("exists"):
            mtime = status.get("mtime")
            when = (
                datetime.datetime.fromtimestamp(mtime).strftime("%Y-%m-%d")
                if mtime
                else "unknown date"
            )
            source = status.get("source", "cache")
            label = f"cached ({source}, updated {when})"
            # Older caches only cover the family-level (meroPy) scoring; say so
            # rather than letting the Samorodnitsky run fail later.
            if not status.get("has_protease"):
                label += " — meroPy scoring only; update for Samorodnitsky"
            if not status.get("has_substrate"):
                label += " — no substrate sites; update for Target Protein tab"
            self.merops_status_var.set(label)
        else:
            self.merops_status_var.set("not downloaded — will download on first run")

    def _on_update_merops(self):
        self._clear_log()
        self.run_button.configure(state="disabled")
        self.update_merops_button.configure(state="disabled")
        self.progress.start(12)
        self.status_var.set("Updating MEROPS data…")

        threading.Thread(target=self._update_merops_worker, daemon=True).start()

    def _update_merops_worker(self):
        try:
            result = meroPy.download_and_cache_merops_data(log=self.log_queue.put)
            self.log_queue.put(("__MEROPS_DONE__", result))
        except Exception as e:  # noqa: BLE001 - surface any failure to the GUI
            self.log_queue.put(("__MEROPS_ERROR__", str(e)))

    # ========================= Run / worker thread =========================
    def _on_run(self):
        input_file = self.input_var.get().strip()
        if not input_file:
            messagebox.showerror(APP_TITLE, "Please choose an input file.")
            return
        if not os.path.exists(input_file):
            messagebox.showerror(APP_TITLE, f"File not found:\n{input_file}")
            return

        output_dir = self.output_var.get().strip() or DEFAULT_OUTPUT_DIR
        try:
            top_families = int(self.top_families_var.get())
            top_substrates = int(self.top_substrates_var.get())
        except (tk.TclError, ValueError):
            messagebox.showerror(
                APP_TITLE, "Top N families/substrates must be positive integers."
            )
            return
        termini = self.termini_var.get()
        scoring_system = self.scoring_var.get()
        try:
            full_confidence_n = int(self.full_confidence_var.get())
            if full_confidence_n <= 0:
                raise ValueError
        except (tk.TclError, ValueError):
            messagebox.showerror(
                APP_TITLE, "Full-confidence count must be a positive integer."
            )
            return

        self._clear_log()
        self.run_button.configure(state="disabled")
        self.update_merops_button.configure(state="disabled")
        self.open_output_button.configure(state="disabled")
        self.progress.start(12)
        self.status_var.set("Running analysis…")

        self.worker_thread = threading.Thread(
            target=self._run_worker,
            args=(
                input_file,
                output_dir,
                top_families,
                top_substrates,
                termini,
                full_confidence_n,
                scoring_system,
            ),
            daemon=True,
        )
        self.worker_thread.start()

    def _run_worker(
        self,
        input_file,
        output_dir,
        top_families,
        top_substrates,
        termini,
        full_confidence_n,
        scoring_system,
    ):
        try:
            df_final = meroPy.run_analysis(
                input_file,
                output_dir,
                top_families=top_families,
                top_substrates=top_substrates,
                termini=termini,
                full_confidence_n=full_confidence_n,
                scoring_system=scoring_system,
                log=self.log_queue.put,
            )
            self.log_queue.put(("__DONE__", (output_dir, df_final)))
        except Exception as e:  # noqa: BLE001 - surface any failure to the GUI
            self.log_queue.put(("__ERROR__", str(e)))

    # ================== Log queue draining (main thread only) ==================
    def _poll_log_queue(self):
        try:
            while True:
                item = self.log_queue.get_nowait()
                if isinstance(item, tuple) and item[0] == "__DONE__":
                    self._on_run_complete(*item[1])
                elif isinstance(item, tuple) and item[0] == "__ERROR__":
                    self._on_run_error(item[1])
                elif isinstance(item, tuple) and item[0] == "__MEROPS_DONE__":
                    self._on_merops_complete(item[1])
                elif isinstance(item, tuple) and item[0] == "__MEROPS_ERROR__":
                    self._on_merops_error(item[1])
                else:
                    self._append_log(str(item))
        except queue.Empty:
            pass
        self.after(100, self._poll_log_queue)

    def _append_log(self, line):
        self.log_text.configure(state="normal")
        self.log_text.insert("end", line + "\n")
        self.log_text.see("end")
        self.log_text.configure(state="disabled")

    def _clear_log(self):
        self.log_text.configure(state="normal")
        self.log_text.delete("1.0", "end")
        self.log_text.configure(state="disabled")

    def _on_run_complete(self, output_dir, df_final=None):
        self.progress.stop()
        self.run_button.configure(state="normal")
        self.update_merops_button.configure(state="normal")
        self.output_dir_result = output_dir
        self.open_output_button.configure(state="normal")
        self.status_var.set(f"Done. Results saved to: {os.path.abspath(output_dir)}")
        self.last_results_df = df_final
        try:
            self.target_tab.set_results(df_final)
        except Exception:  # noqa: BLE001 - never let the map tab break a run
            pass

    def _on_run_error(self, message):
        self.progress.stop()
        self.run_button.configure(state="normal")
        self.update_merops_button.configure(state="normal")
        self.status_var.set("Analysis failed.")
        self._append_log(f"\n❌ Error during analysis: {message}")
        messagebox.showerror(APP_TITLE, f"Analysis failed:\n{message}")

    def _on_merops_complete(self, result):
        pkl_path, n_families = result[0], result[1]
        n_proteases = result[2] if len(result) > 2 else None
        self.progress.stop()
        self.run_button.configure(state="normal")
        self.update_merops_button.configure(state="normal")
        self._refresh_merops_status()
        self.target_tab.substrate_df = None
        counts = f"{n_families} families"
        if n_proteases is not None:
            counts += f" + {n_proteases} proteases"
        self.status_var.set(f"MEROPS data updated: {counts} saved to {pkl_path}")

    def _on_merops_error(self, message):
        self.progress.stop()
        self.run_button.configure(state="normal")
        self.update_merops_button.configure(state="normal")
        self.status_var.set("MEROPS data update failed.")
        self._append_log(f"\n❌ Error updating MEROPS data: {message}")
        messagebox.showerror(APP_TITLE, f"MEROPS data update failed:\n{message}")


def main():
    app = MeropyGUI()
    app.mainloop()


if __name__ == "__main__":
    # Guard against the "spawn" start method (default on macOS/Windows)
    # re-executing the frozen bootloader and popping duplicate GUI windows
    # whenever a dependency launches a child process. Must run before main().
    multiprocessing.freeze_support()
    main()
