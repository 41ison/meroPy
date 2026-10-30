"""
"Target Protein" tab for the meroPy GUI: a 1-D cleavage-site map of a single
protein, from MEROPS substrate records, from the user's peptidomics data, or
both overlaid.

All blocking work (loading the MEROPS substrate table, fetching sequences
from UniProt, parsing the user's input file) runs in daemon threads and
reports back through a queue drained on the Tk main loop.
"""

import os
import queue
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from typing import Dict, List, Optional

# meroPy sets the global pyplot backend to "Agg" so the analysis pipeline can
# render figures from a worker thread. The embedded canvas below uses
# ``Figure`` + ``FigureCanvasTkAgg`` directly, which is independent of the
# pyplot backend, so that setting is left untouched.
import meroPy
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure

import meropy_sequences as seqs
import meropy_target as mt

MODE_REFERENCE = "reference"
MODE_USER = "user"
MODE_OVERLAY = "overlay"

MAX_SUGGESTIONS = 40


class ColorButton(tk.Label):
    """
    A button drawn as a coloured label. ttk/tk buttons ignore ``bg`` on
    macOS (Aqua), so this is the portable way to get a solid red button.
    Supports ``configure(state="normal"|"disabled")`` like a real button.
    """

    def __init__(self, master, text, command, bg="#C0392B", fg="white", **kw):
        super().__init__(
            master,
            text=text,
            bg=bg,
            fg=fg,
            font=("TkDefaultFont", 11, "bold"),
            padx=12,
            pady=4,
            relief="raised",
            bd=2,
            cursor="hand2",
            **kw,
        )
        self._bg = bg
        self._fg = fg
        self._command = command
        self._enabled = True
        self.bind("<Button-1>", self._press)
        self.bind("<ButtonRelease-1>", self._release)
        self.bind(
            "<Enter>",
            lambda e: self._enabled and self.config(bg=self._shade(self._bg, 0.85)),
        )
        self.bind("<Leave>", lambda e: self._enabled and self.config(bg=self._bg))

    @staticmethod
    def _shade(color, factor):
        r, g, b = (int(color[i : i + 2], 16) for i in (1, 3, 5))
        return "#%02x%02x%02x" % tuple(
            max(0, min(255, int(c * factor))) for c in (r, g, b)
        )

    def _press(self, _event):
        if self._enabled:
            self.config(relief="sunken")

    def _release(self, event):
        if not self._enabled:
            return
        self.config(relief="raised")
        inside = (
            0 <= event.x < self.winfo_width() and 0 <= event.y < self.winfo_height()
        )
        if inside and self._command:
            self._command()

    def configure(self, cnf=None, **kw):
        state = kw.pop("state", None)
        if state is not None:
            self._enabled = state != "disabled"
            kw.update(
                bg=self._bg if self._enabled else "#BDC3C7",
                fg=self._fg if self._enabled else "#7F8C8D",
                cursor="hand2" if self._enabled else "arrow",
            )
        return super().configure(cnf, **kw)

    config = configure


class TargetProteinTab(ttk.Frame):
    def __init__(self, master, app):
        super().__init__(master)
        self.app = app  # MeropyGUI: provides input_var, status_var, log

        self.queue: "queue.Queue" = queue.Queue()
        self.substrate_df = None  # MEROPS substrate table
        self.substrate_index: Dict[str, List[str]] = {}  # lowercase label -> acc
        self.user_cleavage_df = None  # process_cleavage_sites output
        self.user_proteins: Dict[str, dict] = {}  # protein_id -> {sequence, name}
        self.user_input_path = None
        self.results_df = None  # annotated df_final from a completed run
        self.fasta_records = {}
        self.busy = False

        self.current_record: Optional[seqs.ProteinRecord] = None
        self.current_merops: List[mt.CleavageSite] = []
        self.current_user: List[mt.CleavageSite] = []
        self.artists = []

        self._build_widgets()
        self.after(100, self._poll_queue)
        self._on_mode_change()

    # ------------------------------------------------------------------
    # Layout
    # ------------------------------------------------------------------
    def _build_widgets(self):
        pad = {"padx": 6, "pady": 3}
        self.columnconfigure(0, weight=1)
        self.rowconfigure(3, weight=3)
        self.rowconfigure(4, weight=1)

        # --- Row 0: mode -------------------------------------------------
        mode_frame = ttk.LabelFrame(self, text="Mode")
        mode_frame.grid(row=0, column=0, sticky="ew", **pad)
        self.mode_var = tk.StringVar(value=MODE_REFERENCE)
        for text, value in (
            ("MEROPS reference (standalone)", MODE_REFERENCE),
            ("User data", MODE_USER),
            ("Comparative overlay", MODE_OVERLAY),
        ):
            ttk.Radiobutton(
                mode_frame,
                text=text,
                variable=self.mode_var,
                value=value,
                command=self._on_mode_change,
            ).pack(side="left", padx=6)
        self.reset_button = ttk.Button(
            mode_frame, text="Reset tab", command=self._on_reset
        )
        self.reset_button.pack(side="right", padx=6)
        self.merops_info_var = tk.StringVar(value="MEROPS substrate table: not loaded")
        ttk.Label(mode_frame, textvariable=self.merops_info_var).pack(
            side="right", padx=6
        )

        # --- Row 1: protein selection -----------------------------------
        sel = ttk.LabelFrame(self, text="Target substrate")
        sel.grid(row=1, column=0, sticky="ew", **pad)
        sel.columnconfigure(1, weight=1)

        # Row 0: user data (first step for User data / Overlay modes), kept at
        # the top as a solid red button so it is the first thing users see.
        self.user_data_label = ttk.Label(sel, text="1. User data file:")
        self.user_data_label.grid(row=0, column=0, sticky="w", padx=4, pady=(2, 6))
        self.user_file_var = tk.StringVar(value="(none loaded)")
        ttk.Label(sel, textvariable=self.user_file_var).grid(
            row=0, column=1, sticky="w", padx=4, pady=(2, 6)
        )
        self.load_user_button = ColorButton(
            sel, text="Load user data…", command=self._on_load_user_data
        )
        self.load_user_button.grid(
            row=0, column=2, columnspan=2, sticky="ew", padx=2, pady=(2, 6)
        )
        self.user_info_var = tk.StringVar(value="")
        ttk.Label(sel, textvariable=self.user_info_var).grid(
            row=0, column=4, sticky="w", padx=4, pady=(2, 6)
        )

        ttk.Label(sel, text="2. Protein:").grid(row=1, column=0, sticky="w", padx=4)
        self.query_var = tk.StringVar()
        self.query_combo = ttk.Combobox(sel, textvariable=self.query_var)
        self.query_combo.grid(row=1, column=1, sticky="ew", padx=4)
        self.query_combo.bind("<KeyRelease>", self._on_query_keyrelease)
        self.query_combo.bind("<Return>", lambda e: self._on_map())
        self.query_combo.bind("<<ComboboxSelected>>", lambda e: self._on_map())
        self.map_button = ttk.Button(sel, text="Map", command=self._on_map)
        self.map_button.grid(row=1, column=2, padx=2)
        self.uniprot_button = ttk.Button(
            sel, text="Search UniProt…", command=self._on_search_uniprot
        )
        self.uniprot_button.grid(row=1, column=3, padx=2)

        ttk.Label(sel, text="Organism:").grid(row=2, column=0, sticky="w", padx=4)
        self.organism_var = tk.StringVar(value="Homo sapiens")
        self.organism_combo = ttk.Combobox(
            sel,
            textvariable=self.organism_var,
            values=["All", "Homo sapiens"],
            width=30,
        )
        self.organism_combo.grid(row=2, column=1, sticky="w", padx=4)
        self.organism_combo.bind(
            "<<ComboboxSelected>>", lambda e: self._rebuild_suggestions()
        )
        self.organism_combo.bind("<Return>", lambda e: self._rebuild_suggestions())

        ttk.Label(sel, text="Sequence FASTA (optional, offline):").grid(
            row=3, column=0, sticky="w", padx=4
        )
        self.fasta_var = tk.StringVar()
        ttk.Entry(sel, textvariable=self.fasta_var, state="readonly").grid(
            row=3, column=1, sticky="ew", padx=4
        )
        ttk.Button(sel, text="Browse…", command=self._browse_fasta).grid(
            row=3, column=2, padx=2
        )
        ttk.Button(sel, text="Clear", command=self._clear_fasta).grid(
            row=3, column=3, padx=2
        )

        # --- Row 2: filters ---------------------------------------------
        filt = ttk.LabelFrame(self, text="Filters")
        filt.grid(row=2, column=0, sticky="ew", **pad)

        ttk.Label(filt, text="Catalytic type:").grid(
            row=0, column=0, sticky="w", padx=4
        )
        ct_frame = ttk.Frame(filt)
        ct_frame.grid(row=0, column=1, sticky="w")
        self.ct_vars: Dict[str, tk.BooleanVar] = {}
        for ct in meroPy.CATALYTIC_TYPE_ORDER + (mt.USER_SITE_TYPE,):
            var = tk.BooleanVar(value=True)
            self.ct_vars[ct] = var
            ttk.Checkbutton(ct_frame, text=ct, variable=var, command=self._redraw).pack(
                side="left"
            )

        ttk.Label(filt, text="MEROPS cleavage type:").grid(
            row=1, column=0, sticky="w", padx=4
        )
        cl_frame = ttk.Frame(filt)
        cl_frame.grid(row=1, column=1, sticky="w")
        self.cl_vars: Dict[str, tk.BooleanVar] = {}
        for cl in mt.CLEAVAGE_TYPES:
            var = tk.BooleanVar(value=True)
            self.cl_vars[cl] = var
            ttk.Checkbutton(cl_frame, text=cl, variable=var, command=self._redraw).pack(
                side="left"
            )

        ttk.Label(filt, text="Sample group:").grid(row=2, column=0, sticky="w", padx=4)
        sg_frame = ttk.Frame(filt)
        sg_frame.grid(row=2, column=1, sticky="w")
        self.sample_group_var = tk.StringVar(value="All")
        self.sample_group_combo = ttk.Combobox(
            sg_frame,
            textvariable=self.sample_group_var,
            values=["All"],
            width=20,
            state="readonly",
        )
        self.sample_group_combo.pack(side="left")
        self.sample_group_combo.bind("<<ComboboxSelected>>", lambda e: self._redraw())
        ttk.Label(sg_frame, text="   Match tolerance (residues):").pack(side="left")
        self.tolerance_var = tk.IntVar(value=0)
        ttk.Spinbox(
            sg_frame,
            from_=0,
            to=5,
            width=3,
            textvariable=self.tolerance_var,
            command=self._redraw,
        ).pack(side="left")

        # --- Row 3: plot ------------------------------------------------
        plot_frame = ttk.Frame(self)
        plot_frame.grid(row=3, column=0, sticky="nsew", **pad)
        self.figure = Figure(figsize=(9, 3.2), dpi=100)
        self.ax = self.figure.add_subplot(111)
        self.ax.set_axis_off()
        self.canvas = FigureCanvasTkAgg(self.figure, master=plot_frame)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        toolbar_frame = ttk.Frame(plot_frame)
        toolbar_frame.pack(fill="x")
        self.toolbar = NavigationToolbar2Tk(self.canvas, toolbar_frame)
        self.toolbar.update()
        self.annotation = None
        self.canvas.mpl_connect("motion_notify_event", self._on_hover)
        self.canvas.mpl_connect("button_press_event", self._on_click)

        # --- Row 4: table + export ----------------------------------------
        bottom = ttk.Frame(self)
        bottom.grid(row=4, column=0, sticky="nsew", **pad)
        bottom.columnconfigure(0, weight=1)
        bottom.rowconfigure(0, weight=1)

        cols = (
            "pos",
            "bond",
            "source",
            "status",
            "catalytic_type",
            "peptidase",
            "motif",
            "evidence",
            "sample_group",
            "count",
            "reference",
        )
        self.tree = ttk.Treeview(bottom, columns=cols, show="headings", height=6)
        widths = {
            "pos": 50,
            "bond": 120,
            "source": 60,
            "status": 80,
            "catalytic_type": 110,
            "peptidase": 160,
            "motif": 90,
            "evidence": 120,
            "sample_group": 90,
            "count": 50,
            "reference": 160,
        }
        for c in cols:
            self.tree.heading(c, text=c.replace("_", " "))
            self.tree.column(
                c, width=widths[c], stretch=c in ("peptidase", "reference")
            )
        self.tree.grid(row=0, column=0, sticky="nsew")
        vsb = ttk.Scrollbar(bottom, orient="vertical", command=self.tree.yview)
        self.tree.configure(yscrollcommand=vsb.set)
        vsb.grid(row=0, column=1, sticky="ns")
        self.tree.bind("<<TreeviewSelect>>", self._on_tree_select)
        self.tree_sites = {}

        export = ttk.Frame(bottom)
        export.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(4, 0))
        ttk.Button(
            export, text="Export PNG", command=lambda: self._export_figure("png")
        ).pack(side="left")
        ttk.Button(
            export, text="Export SVG", command=lambda: self._export_figure("svg")
        ).pack(side="left", padx=(4, 0))
        ttk.Button(export, text="Export CSV", command=self._export_csv).pack(
            side="left", padx=(4, 0)
        )
        self.tab_status_var = tk.StringVar(value="")
        ttk.Label(export, textvariable=self.tab_status_var, anchor="w").pack(
            side="left", padx=12, fill="x", expand=True
        )
        self.tab_progress = ttk.Progressbar(export, mode="indeterminate", length=120)
        self.tab_progress.pack(side="right")

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------
    def _status(self, text):
        self.tab_status_var.set(text)

    def _set_busy(self, busy, message=""):
        self.busy = busy
        if busy:
            self.tab_progress.start(12)
            self._status(message)
        else:
            self.tab_progress.stop()
        state = "disabled" if busy else "normal"
        for w in (self.map_button, self.uniprot_button, self.load_user_button):
            w.configure(state=state)

    def _mode(self):
        return self.mode_var.get()

    def _needs_merops(self):
        return self._mode() in (MODE_REFERENCE, MODE_OVERLAY)

    def _needs_user(self):
        return self._mode() in (MODE_USER, MODE_OVERLAY)

    def _on_reset(self):
        """Clear the selection, map, filters, user data and FASTA. The MEROPS
        substrate table (expensive to load) and analysis results are kept."""
        if self.busy:
            return
        self.current_record = None
        self.current_merops = []
        self.current_user = []
        self.artists = []
        self.annotation = None

        self.query_var.set("")
        self.organism_var.set("Homo sapiens")
        self._clear_fasta()
        self.user_cleavage_df = None
        self.user_proteins = {}
        self.user_input_path = None
        self.user_file_var.set("(none loaded)")
        self.user_info_var.set("")

        for var in list(self.ct_vars.values()) + list(self.cl_vars.values()):
            var.set(True)
        self.sample_group_combo.configure(values=["All"])
        self.sample_group_var.set("All")
        self.tolerance_var.set(0)

        self.ax.clear()
        self.ax.set_axis_off()
        self.canvas.draw_idle()
        self.tree.delete(*self.tree.get_children())
        self.tree_sites = {}

        self.mode_var.set(MODE_REFERENCE)
        self._on_mode_change()
        self._status("Tab reset.")

    def _on_mode_change(self):
        ref = self._mode() == MODE_REFERENCE
        self.organism_combo.configure(state="normal" if ref else "disabled")
        self.uniprot_button.configure(state="normal" if ref else "disabled")
        self.sample_group_combo.configure(
            state="readonly" if self._needs_user() else "disabled"
        )
        # The user-data row is the first step in User/Overlay modes and
        # optional in reference mode; say so in the label.
        self.user_data_label.configure(
            text="1. User data file:"
            if self._needs_user()
            else "User data file (not needed in this mode):"
        )
        if self._needs_merops() and self.substrate_df is None and not self.busy:
            self._load_substrates_async()
        self._rebuild_suggestions()

    # ------------------------------------------------------------------
    # Background loading
    # ------------------------------------------------------------------
    def _load_substrates_async(self):
        self._set_busy(True, "Loading MEROPS substrate cleavage table…")

        def worker():
            try:
                df = meroPy.load_substrate_cleavages(log=self.app.log_queue.put)
                self.queue.put(("substrates", df))
            except Exception as e:  # noqa: BLE001
                self.queue.put(("error", f"Could not load MEROPS substrate data: {e}"))

        threading.Thread(target=worker, daemon=True).start()

    def _on_load_user_data(self):
        path = self.app.input_var.get().strip()
        if not path:
            path = filedialog.askopenfilename(
                title="Select proteomics data file",
                filetypes=[
                    ("Supported files", "*.tsv *.csv *.txt *.xlsx"),
                    ("All files", "*.*"),
                ],
            )
            if not path:
                return
            self.app.input_var.set(path)
        if not os.path.exists(path):
            messagebox.showerror("meroPy", f"File not found:\n{path}")
            return
        self._set_busy(True, "Loading user data…")

        def worker():
            try:
                analyzer = meroPy.MeropsAnalyzer(use_local_data=False)
                analyzer.termini = "both"
                df = analyzer.load_proteomics_data(path)
                cleavage_df, _ = analyzer.process_cleavage_sites(df)
                proteins = {}
                for r in df.drop_duplicates("protein_id").itertuples(index=False):
                    proteins[str(r.protein_id)] = {
                        "sequence": str(r.protein_sequence).upper(),
                        "name": str(getattr(r, "substrate_name", r.protein_id)),
                    }
                self.queue.put(("user_data", (path, cleavage_df, proteins)))
            except Exception as e:  # noqa: BLE001
                self.queue.put(("error", f"Could not load user data: {e}"))

        threading.Thread(target=worker, daemon=True).start()

    def set_results(self, results_df):
        """Called by the main window after an analysis run completes."""
        self.results_df = results_df
        if results_df is not None and not getattr(results_df, "empty", True):
            self._status(
                "Analysis results available: user pins now coloured by predicted catalytic type."
            )
            if self.current_record is not None and self._needs_user():
                self._on_map()

    def _poll_queue(self):
        try:
            while True:
                kind, payload = self.queue.get_nowait()
                if kind == "substrates":
                    self._set_busy(False)
                    if payload is None or payload.empty:
                        self.merops_info_var.set("MEROPS substrate table: unavailable")
                        messagebox.showwarning(
                            "meroPy",
                            "No MEROPS substrate cleavage data available. Use "
                            "'Update MEROPS data' on the Analysis tab (requires internet).",
                        )
                    else:
                        self.substrate_df = payload
                        self._build_substrate_index()
                        self.merops_info_var.set(
                            f"MEROPS substrate table: {len(payload):,} sites, "
                            f"{payload['substrate_acc'].nunique():,} substrates"
                        )
                        self._status("MEROPS substrate table loaded.")
                        self._rebuild_suggestions()
                elif kind == "user_data":
                    self._set_busy(False)
                    path, cleavage_df, proteins = payload
                    self.user_input_path = path
                    self.user_cleavage_df = cleavage_df
                    self.user_proteins = proteins
                    self.user_file_var.set(os.path.basename(path))
                    groups = (
                        sorted(cleavage_df["sample_group"].astype(str).unique())
                        if not cleavage_df.empty
                        else []
                    )
                    self.sample_group_combo.configure(values=["All"] + groups)
                    self.sample_group_var.set("All")
                    self.user_info_var.set(
                        f"{len(proteins)} proteins, {len(cleavage_df)} termini"
                    )
                    self._status("User data loaded.")
                    self._rebuild_suggestions()
                elif kind == "sequence":
                    self._set_busy(False)
                    rec, merops_sites, user_sites, warning = payload
                    self._show_protein(rec, merops_sites, user_sites, warning)
                elif kind == "uniprot_hits":
                    self._set_busy(False)
                    self._show_uniprot_hits(payload)
                elif kind == "error":
                    self._set_busy(False)
                    self._status(payload)
                    messagebox.showerror("meroPy", payload)
        except queue.Empty:
            pass
        self.after(100, self._poll_queue)

    # ------------------------------------------------------------------
    # Suggestions / autocomplete
    # ------------------------------------------------------------------
    def _build_substrate_index(self):
        df = self.substrate_df
        self.substrate_index = {}
        self._acc_organism = {}
        organisms = set()
        for acc, name, org in (
            df[["substrate_acc", "substrate_name", "organism"]]
            .drop_duplicates()
            .itertuples(index=False)
        ):
            label = f"{acc} - {name}" if name else acc
            self.substrate_index.setdefault(label, acc)
            self._acc_organism.setdefault(acc, org or "")
            if org:
                organisms.add(org.split(" (")[0])
        orgs = ["All", "Homo sapiens"] + sorted(
            o for o in organisms if o != "Homo sapiens"
        )
        self.organism_combo.configure(values=orgs)

    def _candidate_labels(self) -> List[str]:
        labels = []
        if self._mode() == MODE_REFERENCE and self.substrate_index:
            org_filter = self.organism_var.get().strip()
            for label, acc in self.substrate_index.items():
                if org_filter and org_filter != "All":
                    if (
                        org_filter.lower()
                        not in self._acc_organism.get(acc, "").lower()
                    ):
                        continue
                labels.append(label)
        elif self._needs_user():
            for pid, info in self.user_proteins.items():
                name = info.get("name", "")
                labels.append(f"{pid} - {name}" if name and name != pid else pid)
        return labels

    def _rebuild_suggestions(self):
        self._all_labels = sorted(set(self._candidate_labels()))
        self.query_combo.configure(values=self._all_labels[:MAX_SUGGESTIONS])

    def _on_query_keyrelease(self, event):
        if event.keysym in ("Return", "Up", "Down", "Escape", "Tab"):
            return
        text = self.query_var.get().strip().lower()
        if not text:
            self.query_combo.configure(values=self._all_labels[:MAX_SUGGESTIONS])
            return
        starts = [l for l in self._all_labels if l.lower().startswith(text)]
        contains = [
            l
            for l in self._all_labels
            if text in l.lower() and not l.lower().startswith(text)
        ]
        self.query_combo.configure(values=(starts + contains)[:MAX_SUGGESTIONS])

    def _resolve_query(self):
        """Return (key, label). In reference mode key is a UniProt accession;
        in user modes it is the protein_id from the input file."""
        text = self.query_var.get().strip()
        if not text:
            return None, None
        if self._mode() == MODE_REFERENCE:
            if text in self.substrate_index:
                return self.substrate_index[text], text
            acc = seqs.extract_accession(text.split(" - ")[0])
            return acc, text
        # user modes
        pid = text.split(" - ")[0]
        if pid in self.user_proteins:
            return pid, text
        # allow typing an accession that matches part of an id (sp|P02765|...)
        for candidate in self.user_proteins:
            if seqs.extract_accession(candidate) == seqs.extract_accession(pid):
                return candidate, candidate
        return None, text

    # ------------------------------------------------------------------
    # Mapping
    # ------------------------------------------------------------------
    def _on_map(self):
        if self.busy:
            return
        mode = self._mode()
        if self._needs_merops() and self.substrate_df is None:
            self._load_substrates_async()
            self._status("MEROPS table still loading; try again in a moment.")
            return
        if self._needs_user() and self.user_cleavage_df is None:
            messagebox.showinfo(
                "meroPy",
                "No user data loaded yet. Click the 'Load user data…' button at "
                "the top of the 'Target protein' section first.",
            )
            return
        key, label = self._resolve_query()
        if not key:
            messagebox.showinfo("meroPy", "Enter or select a protein first.")
            return

        tolerance = int(self.tolerance_var.get() or 0)
        fasta_path = self.fasta_var.get().strip()
        results_df = self.results_df
        self._set_busy(True, f"Mapping {label}…")

        def worker():
            try:
                warning = ""
                if mode == MODE_REFERENCE:
                    acc = key
                    try:
                        rec = seqs.get_protein_record(
                            acc, fasta_records=self.fasta_records
                        )
                    except Exception as e:  # noqa: BLE001
                        rec = None
                        warning = f"Sequence not available ({e}); map drawn from MEROPS positions only."
                    merops_sites = mt.merops_sites_for(
                        acc, self.substrate_df, rec.sequence if rec else None
                    )
                    if rec is None:
                        length = max([s.pos for s in merops_sites] + [1]) + 1
                        rec = seqs.ProteinRecord(
                            accession=acc, sequence="", name=label or acc, source="none"
                        )
                        rec.extra["length"] = length
                    user_sites = []
                else:
                    pid = key
                    info = self.user_proteins[pid]
                    acc = seqs.extract_accession(pid)
                    name = info.get("name", pid)
                    if name in (pid, acc, "") and self.substrate_df is not None:
                        hit = self.substrate_df.loc[
                            self.substrate_df["substrate_acc"] == acc, "substrate_name"
                        ]
                        name = hit.iloc[0] if len(hit) else ""
                    rec = seqs.ProteinRecord(
                        accession=acc,
                        sequence=info["sequence"],
                        name=name,
                        source="user-data",
                    )
                    user_sites = mt.user_sites_for(
                        pid, self.user_cleavage_df, rec.sequence, results_df
                    )
                    merops_sites = []
                    if mode == MODE_OVERLAY:
                        merops_sites = mt.merops_sites_for(
                            acc, self.substrate_df, rec.sequence
                        )
                        if not merops_sites:
                            warning = f"No MEROPS records for {acc}."
                        mt.compare_sites(user_sites, merops_sites, tolerance=tolerance)
                if not merops_sites and not user_sites and not warning:
                    warning = "No cleavage sites found for this protein."
                self.queue.put(("sequence", (rec, merops_sites, user_sites, warning)))
            except Exception as e:  # noqa: BLE001
                self.queue.put(("error", f"Mapping failed: {e}"))

        threading.Thread(target=worker, daemon=True).start()

    def _show_protein(self, rec, merops_sites, user_sites, warning):
        self.current_record = rec
        self.current_merops = merops_sites
        self.current_user = user_sites
        src = {
            "uniprot": "UniProt",
            "cache": "UniProt (cached)",
            "fasta": "FASTA",
            "user-data": "input file",
            "none": "no sequence",
        }.get(rec.source, rec.source)
        length = rec.length or rec.extra.get("length", 0)
        self._status(
            f"{rec.accession}: {rec.name or ''} — {length} aa ({src}); "
            f"{len(merops_sites)} MEROPS sites, {len(user_sites)} user sites. {warning}"
        )
        if warning:
            self.app.log_queue.put(f"[Target protein] {warning}")
        self._redraw()

    def _filtered_sites(self):
        cts = [ct for ct, v in self.ct_vars.items() if v.get()]
        cls = [cl for cl, v in self.cl_vars.items() if v.get()]
        sg = self.sample_group_var.get()
        groups = None if sg in ("", "All") else [sg]
        merops = mt.filter_sites(
            self.current_merops, catalytic_types=cts, cleavage_types=cls
        )
        user = mt.filter_sites(
            self.current_user, catalytic_types=cts, sample_groups=groups
        )
        return merops, user

    def _redraw(self):
        rec = self.current_record
        if rec is None:
            return
        if self._mode() == MODE_OVERLAY:
            mt.compare_sites(
                self.current_user,
                self.current_merops,
                int(self.tolerance_var.get() or 0),
            )
        merops, user = self._filtered_sites()
        length = rec.length or rec.extra.get("length", 1)
        title = (
            rec.accession
            if rec.name in ("", rec.accession)
            else f"{rec.accession}  {rec.name}"
        )
        self.annotation = None
        self.artists = mt.build_sequence_map(
            self.ax, length, merops, user, title=title, sequence=rec.sequence or None
        )
        self.figure.subplots_adjust(left=0.03, right=0.98, top=0.86, bottom=0.42)
        self.canvas.draw_idle()
        self._fill_table(merops + user)

    def _fill_table(self, sites):
        self.tree.delete(*self.tree.get_children())
        self.tree_sites = {}
        seq = self.current_record.sequence if self.current_record else None
        for s in sorted(sites, key=lambda x: (x.pos, x.source)):
            pep = (
                f"{s.peptidase_name} [{s.peptidase_code}]"
                if s.source == "merops"
                else (f"{s.predicted_family} (pred.)" if s.predicted_family else "")
            )
            ev = (
                ", ".join(x for x in (s.evidence, s.cleavage_type) if x)
                if s.source == "merops"
                else s.terminus + "-term"
            )
            iid = self.tree.insert(
                "",
                "end",
                values=(
                    s.pos,
                    mt.bond_label(seq, s.pos, s.motif),
                    s.source,
                    s.status,
                    s.catalytic_type,
                    pep,
                    mt.format_motif(s.motif),
                    ev,
                    s.sample_group,
                    s.count,
                    s.reference,
                ),
            )
            self.tree_sites[iid] = s

    # ------------------------------------------------------------------
    # Interaction
    # ------------------------------------------------------------------
    def _ensure_annotation(self):
        if self.annotation is None:
            self.annotation = self.ax.annotate(
                "",
                xy=(0, 0),
                xytext=(12, 12),
                textcoords="offset points",
                bbox={"boxstyle": "round", "fc": "#FFFFE0", "ec": "#999"},
                arrowprops={"arrowstyle": "->"},
                fontsize=8,
                zorder=10,
                family="monospace",
            )
            self.annotation.set_visible(False)
        return self.annotation

    def _show_site_annotation(self, artist, site):
        ann = self._ensure_annotation()
        x, y = artist.get_xdata()[0], artist.get_ydata()[0]
        ann.xy = (x, y)
        ann.set_text(
            mt.tooltip_text(
                site, self.current_record.sequence if self.current_record else None
            )
        )
        # Keep the box inside the axes: flip to the left on the right half.
        xmin, xmax = self.ax.get_xlim()
        ann.set_ha("right" if x > (xmin + xmax) / 2 else "left")
        ann.xyann = (-12, 12) if x > (xmin + xmax) / 2 else (12, 12)
        ann.set_visible(True)
        self.canvas.draw_idle()

    def _on_hover(self, event):
        if event.inaxes != self.ax or not self.artists:
            return
        for artist, site in self.artists:
            hit, _ = artist.contains(event)
            if hit:
                self._show_site_annotation(artist, site)
                return
        if self.annotation is not None and self.annotation.get_visible():
            self.annotation.set_visible(False)
            self.canvas.draw_idle()

    def _on_click(self, event):
        if event.inaxes != self.ax or self.toolbar.mode:
            return
        for artist, site in self.artists:
            hit, _ = artist.contains(event)
            if hit:
                for iid, s in self.tree_sites.items():
                    if s is site:
                        self.tree.selection_set(iid)
                        self.tree.see(iid)
                        break
                return

    def _on_tree_select(self, event):
        sel = self.tree.selection()
        if not sel:
            return
        site = self.tree_sites.get(sel[0])
        for artist, s in self.artists:
            if s is site:
                self._show_site_annotation(artist, s)
                return

    # ------------------------------------------------------------------
    # UniProt search
    # ------------------------------------------------------------------
    def _on_search_uniprot(self):
        text = self.query_var.get().strip().split(" - ")[0]
        if not text:
            messagebox.showinfo(
                "meroPy", "Type a gene name, protein name or accession first."
            )
            return
        organism = self.organism_var.get().strip()
        organism = None if organism in ("", "All") else organism
        self._set_busy(True, f"Searching UniProt for '{text}'…")

        def worker():
            try:
                hits = seqs.search_uniprot(text, organism=organism)
                self.queue.put(("uniprot_hits", hits))
            except Exception as e:  # noqa: BLE001
                self.queue.put(("error", f"UniProt search failed: {e}"))

        threading.Thread(target=worker, daemon=True).start()

    def _show_uniprot_hits(self, hits):
        if not hits:
            messagebox.showinfo("meroPy", "No UniProt entries matched.")
            return
        dlg = tk.Toplevel(self)
        dlg.title("UniProt matches")
        dlg.transient(self.winfo_toplevel())
        cols = ("accession", "gene", "name", "organism", "length", "merops")
        tree = ttk.Treeview(
            dlg, columns=cols, show="headings", height=min(12, len(hits))
        )
        for c, w in zip(cols, (90, 80, 260, 160, 60, 80)):
            tree.heading(c, text=c)
            tree.column(c, width=w)
        known = (
            set(self.substrate_df["substrate_acc"])
            if self.substrate_df is not None
            else set()
        )
        for h in hits:
            tree.insert(
                "",
                "end",
                values=(
                    h["accession"],
                    h["gene"],
                    h["name"],
                    h["organism"],
                    h["length"],
                    "yes" if h["accession"] in known else "no",
                ),
            )
        tree.pack(fill="both", expand=True, padx=8, pady=8)

        def choose(event=None):
            sel = tree.selection()
            if not sel:
                return
            acc = tree.item(sel[0])["values"][0]
            name = tree.item(sel[0])["values"][2]
            self.query_var.set(f"{acc} - {name}")
            dlg.destroy()
            self._on_map()

        tree.bind("<Double-1>", choose)
        ttk.Button(dlg, text="Map selected", command=choose).pack(pady=(0, 8))

    # ------------------------------------------------------------------
    # FASTA
    # ------------------------------------------------------------------
    def _browse_fasta(self):
        path = filedialog.askopenfilename(
            title="Select FASTA file",
            filetypes=[("FASTA", "*.fasta *.fa *.faa *.txt"), ("All files", "*.*")],
        )
        if not path:
            return
        try:
            self.fasta_records = seqs.load_fasta(path)
        except Exception as e:  # noqa: BLE001
            messagebox.showerror("meroPy", f"Could not read FASTA:\n{e}")
            return
        self.fasta_var.set(path)
        self._status(f"Loaded {len(self.fasta_records)} FASTA records.")

    def _clear_fasta(self):
        self.fasta_records = {}
        self.fasta_var.set("")

    # ------------------------------------------------------------------
    # Export
    # ------------------------------------------------------------------
    def _default_stem(self):
        if self.current_record is None:
            return "target_protein"
        return f"{self.current_record.accession}_cleavage_map"

    def _export_figure(self, fmt):
        if self.current_record is None:
            messagebox.showinfo("meroPy", "Map a protein first.")
            return
        path = filedialog.asksaveasfilename(
            title=f"Export {fmt.upper()}",
            defaultextension=f".{fmt}",
            initialfile=f"{self._default_stem()}.{fmt}",
            filetypes=[(fmt.upper(), f"*.{fmt}")],
        )
        if not path:
            return
        if self.annotation is not None:
            self.annotation.set_visible(False)
        self.figure.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
        self._status(f"Saved {path}")

    def _export_csv(self):
        if self.current_record is None:
            messagebox.showinfo("meroPy", "Map a protein first.")
            return
        path = filedialog.asksaveasfilename(
            title="Export CSV",
            defaultextension=".csv",
            initialfile=f"{self._default_stem()}.csv",
            filetypes=[("CSV", "*.csv")],
        )
        if not path:
            return
        merops, user = self._filtered_sites()
        df = mt.sites_to_dataframe(merops + user, self.current_record.sequence or None)
        df.insert(0, "accession", self.current_record.accession)
        df.to_csv(path, index=False)
        self._status(f"Saved {path} ({len(df)} sites)")
