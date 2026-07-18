"""
meroPy desktop GUI

A Tkinter front-end for meroPy.run_analysis(), replacing the CLI's
argparse + blocking input() prompts with widgets. This module (not
meroPy.py) is the PyInstaller entry point for the packaged app.

Author: Alison FA Chaves
"""

import os
import queue
import subprocess
import sys
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import meroPy


APP_TITLE = "meroPy"
DEFAULT_OUTPUT_DIR = "merops_output"


class MeropyGUI(tk.Tk):
    def __init__(self):
        super().__init__()

        self.title(APP_TITLE)
        self.geometry("760x640")
        self.minsize(640, 520)

        self.log_queue = queue.Queue()
        self.worker_thread = None
        self.output_dir_result = None

        self._set_app_icon()
        self._build_widgets()
        self.after(100, self._poll_log_queue)

    def _set_app_icon(self):
        """
        Set the window/taskbar icon. Purely cosmetic — any failure here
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
                # Keep a reference alive on the instance — Tk drops the
                # image if it gets garbage collected.
                self._icon_image = tk.PhotoImage(file=png_path)
                self.iconphoto(True, self._icon_image)
        except Exception:
            pass

    # ------------------------------------------------------------------
    # Layout
    # ------------------------------------------------------------------
    def _build_widgets(self):
        pad = {"padx": 8, "pady": 6}

        form = ttk.Frame(self)
        form.pack(fill="x", **pad)
        form.columnconfigure(1, weight=1)

        # Input file
        ttk.Label(form, text="Input file:").grid(row=0, column=0, sticky="w")
        self.input_var = tk.StringVar()
        ttk.Entry(form, textvariable=self.input_var, state="readonly").grid(
            row=0, column=1, sticky="ew", padx=(4, 4)
        )
        ttk.Button(form, text="Browse…", command=self._browse_input).grid(
            row=0, column=2
        )

        # Output directory
        ttk.Label(form, text="Output directory:").grid(row=1, column=0, sticky="w")
        self.output_var = tk.StringVar(value=DEFAULT_OUTPUT_DIR)
        ttk.Entry(form, textvariable=self.output_var).grid(
            row=1, column=1, sticky="ew", padx=(4, 4)
        )
        ttk.Button(form, text="Browse…", command=self._browse_output).grid(
            row=1, column=2
        )

        # Top N families
        ttk.Label(form, text="Top N families per catalytic type:").grid(
            row=2, column=0, sticky="w"
        )
        self.top_families_var = tk.IntVar(value=3)
        ttk.Spinbox(
            form, from_=1, to=999, textvariable=self.top_families_var, width=8
        ).grid(row=2, column=1, sticky="w")

        # Top N substrates
        ttk.Label(form, text="Top N substrates to display:").grid(
            row=3, column=0, sticky="w"
        )
        self.top_substrates_var = tk.IntVar(value=10)
        ttk.Spinbox(
            form, from_=1, to=999, textvariable=self.top_substrates_var, width=8
        ).grid(row=3, column=1, sticky="w")

        # Termini
        ttk.Label(form, text="Termini to analyze:").grid(row=4, column=0, sticky="w")
        termini_frame = ttk.Frame(form)
        termini_frame.grid(row=4, column=1, sticky="w")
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

        # Run controls
        controls = ttk.Frame(self)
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

        self.progress = ttk.Progressbar(controls, mode="indeterminate", length=200)
        self.progress.pack(side="right")

        # Log pane
        log_frame = ttk.Frame(self)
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

        # Status bar
        self.status_var = tk.StringVar(value="Ready.")
        ttk.Label(self, textvariable=self.status_var, anchor="w").pack(
            fill="x", padx=8, pady=(0, 6)
        )

    # ------------------------------------------------------------------
    # File dialogs
    # ------------------------------------------------------------------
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

    # ------------------------------------------------------------------
    # Run / worker thread
    # ------------------------------------------------------------------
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

        self._clear_log()
        self.run_button.configure(state="disabled")
        self.open_output_button.configure(state="disabled")
        self.progress.start(12)
        self.status_var.set("Running analysis…")

        self.worker_thread = threading.Thread(
            target=self._run_worker,
            args=(input_file, output_dir, top_families, top_substrates, termini),
            daemon=True,
        )
        self.worker_thread.start()

    def _run_worker(
        self, input_file, output_dir, top_families, top_substrates, termini
    ):
        try:
            meroPy.run_analysis(
                input_file,
                output_dir,
                top_families=top_families,
                top_substrates=top_substrates,
                termini=termini,
                log=self.log_queue.put,
            )
            self.log_queue.put(("__DONE__", output_dir))
        except Exception as e:  # noqa: BLE001 - surface any failure to the GUI
            self.log_queue.put(("__ERROR__", str(e)))

    # ------------------------------------------------------------------
    # Log queue draining (main thread only)
    # ------------------------------------------------------------------
    def _poll_log_queue(self):
        try:
            while True:
                item = self.log_queue.get_nowait()
                if isinstance(item, tuple) and item[0] == "__DONE__":
                    self._on_run_complete(item[1])
                elif isinstance(item, tuple) and item[0] == "__ERROR__":
                    self._on_run_error(item[1])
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

    def _on_run_complete(self, output_dir):
        self.progress.stop()
        self.run_button.configure(state="normal")
        self.output_dir_result = output_dir
        self.open_output_button.configure(state="normal")
        self.status_var.set(f"Done. Results saved to: {os.path.abspath(output_dir)}")

    def _on_run_error(self, message):
        self.progress.stop()
        self.run_button.configure(state="normal")
        self.status_var.set("Analysis failed.")
        self._append_log(f"\n❌ Error during analysis: {message}")
        messagebox.showerror(APP_TITLE, f"Analysis failed:\n{message}")


def main():
    app = MeropyGUI()
    app.mainloop()


if __name__ == "__main__":
    main()
