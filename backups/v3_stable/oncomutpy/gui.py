import csv, json, tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox
from .gene_panel import PAN_CANCER_DRIVERS, load_custom_gene_list, load_lung_cancer_panel
from .seq_engine import extract_and_mutate, load_chrom_sequence
from .vcf_parser import get_gene_variants

class OncoMutPyApp:
    def __init__(self, root: tk.Tk, data_dir: Path):
        self.root = root
        self.data_dir = data_dir
        self.vcf_path = data_dir / "clinvar.vcf"
        self.fasta_dir = data_dir / "fasta"
        self.export_dir = data_dir.parent / "exports"
        self.export_dir.mkdir(exist_ok=True)
        self.trans_per_gene = json.loads((data_dir / "trans_per_gene.json").read_text())
        self.mrna_data = json.loads((data_dir / "mrna_final_data.json").read_text())
        self.cds_data = json.loads((data_dir / "cds_final_data.json").read_text())
        self.lung_panel = load_lung_cancer_panel(data_dir / "genes_list.json")
        self.custom_genes, self.all_variants, self.filtered_variants, self.variant_lookup = [], [], [], {}
        self.current_chrom_seq, self.last_result = "", None
        w, h = root.winfo_screenwidth(), root.winfo_screenheight()
        root.geometry(f"{int(w * 0.92)}x{int(h * 0.85)}")
        root.title("OncoMutPy v2.0 — Pan-Cancer Sequence, Variant & Alignment Workbench (SAATK)")
        self._build_ui()

    def _build_ui(self):
        top = tk.Frame(self.root, bg="#1E2124", pady=6, padx=10); top.pack(fill=tk.X)
        tk.Label(top, text="Cohort:", bg="#1E2124", fg="white").pack(side=tk.LEFT)
        self.cohort_var = tk.StringVar(value="Pan-Cancer Drivers")
        cohorts = ["All Human Genes (19,393)", "Pan-Cancer Drivers", "Lung Cancer Panel", "Custom Gene List..."]
        tk.OptionMenu(top, self.cohort_var, *cohorts, command=self._on_cohort_change).pack(side=tk.LEFT, padx=4)
        tk.Label(top, text="Gene:", bg="#1E2124", fg="white").pack(side=tk.LEFT, padx=(6, 0))
        self.gene_var = tk.StringVar(value="Select Gene")
        self.gene_menu = tk.OptionMenu(top, self.gene_var, "Select Gene"); self.gene_menu.pack(side=tk.LEFT, padx=4)
        self.search_var = tk.StringVar()
        ent = tk.Entry(top, textvariable=self.search_var, width=10, bg="#2C2F33", fg="white", insertbackground="white")
        ent.pack(side=tk.LEFT, padx=2); ent.bind("<Return>", lambda _e: self._load_typed_gene())
        tk.Button(top, text="Go", command=self._load_typed_gene, bg="#5865F2", fg="white", relief=tk.FLAT).pack(side=tk.LEFT, padx=2)
        tk.Label(top, text="Transcript:", bg="#1E2124", fg="white").pack(side=tk.LEFT, padx=(6, 0))
        self.tx_var = tk.StringVar(value="Select Transcript")
        self.tx_menu = tk.OptionMenu(top, self.tx_var, "Select Transcript"); self.tx_menu.pack(side=tk.LEFT, padx=4)
        tk.Label(top, text="Filter:", bg="#1E2124", fg="white").pack(side=tk.LEFT, padx=(6, 0))
        self.filter_var = tk.StringVar(value="Pathogenic / Likely")
        filters = ["All Variants", "Pathogenic / Likely", "Drug Response", "Uncertain (VUS)"]
        tk.OptionMenu(top, self.filter_var, *filters, command=lambda _v: self._apply_variant_filter()).pack(side=tk.LEFT, padx=4)
        tk.Label(top, text="Variant:", bg="#1E2124", fg="white").pack(side=tk.LEFT, padx=(6, 0))
        self.mut_var = tk.StringVar(value="Select Mutation")
        self.mut_menu = tk.OptionMenu(top, self.mut_var, "Select Mutation"); self.mut_menu.config(width=32, anchor="w"); self.mut_menu.pack(side=tk.LEFT, padx=4)
        tk.Button(top, text="Export FASTA", command=self._export_fasta, bg="#43B581", fg="white", relief=tk.FLAT).pack(side=tk.RIGHT, padx=3)
        tk.Button(top, text="Export CSV", command=self._export_csv, bg="#7289DA", fg="white", relief=tk.FLAT).pack(side=tk.RIGHT, padx=3)
        self.status_var = tk.StringVar(value="Ready. Pick a gene or type any gene symbol (e.g. TP53, BRAF, BRCA1) and click Go.")
        tk.Label(self.root, textvariable=self.status_var, bg="#2C2F33", fg="#7289DA", anchor="w", padx=10, pady=3).pack(fill=tk.X)
        self.impact_var = tk.StringVar(value="Functional Impact: - | Protein Identity: - | CDS GC%: -")
        tk.Label(self.root, textvariable=self.impact_var, bg="#23272A", fg="#FAA61A", anchor="w", padx=10, pady=3, font=("Consolas", 10, "bold")).pack(fill=tk.X)
        panes = tk.PanedWindow(self.root, orient=tk.HORIZONTAL, sashwidth=4, bg="#1E2124"); panes.pack(fill=tk.BOTH, expand=True)
        self.left_boxes = self._make_pane(panes, "Wild-Type (Reference)"); self.right_boxes = self._make_pane(panes, "Mutant (ClinVar Variant)")
        self._refresh_gene_list()

    def _make_pane(self, parent, title: str):
        frame = tk.Frame(parent, bg="#2C2F33", padx=8, pady=6); parent.add(frame)
        tk.Label(frame, text=title, font=("Segoe UI", 11, "bold"), bg="#2C2F33", fg="white").pack(anchor="w")
        boxes = {}
        for key, label in [("mrna", "mRNA Sequence"), ("cds", "Coding Sequence (CDS)"), ("prot", "Protein Sequence")]:
            tk.Label(frame, text=label, bg="#2C2F33", fg="#B9BBBE").pack(anchor="w", pady=(6, 0))
            txt = tk.Text(frame, height=8, bg="#23272A", fg="white", wrap=tk.CHAR, font=("Consolas", 10))
            txt.pack(fill=tk.BOTH, expand=True); txt.tag_config("mut", background="#F04747", foreground="white"); boxes[key] = txt
        return boxes

    @staticmethod
    def _set_menu(menu_widget, var, options, callback):
        menu = menu_widget["menu"]; menu.delete(0, "end")
        for opt in options[:250]:
            menu.add_command(label=opt, command=lambda v=opt: (var.set(v), callback(v)))

    def _on_cohort_change(self, val):
        if val == "Custom Gene List...":
            path = filedialog.askopenfilename(title="Select Gene List (.txt or .json)")
            if path: self.custom_genes = load_custom_gene_list(path)
        self._refresh_gene_list()

    def _refresh_gene_list(self):
        all_genes = set(self.trans_per_gene.keys()); mode = self.cohort_var.get()
        if mode == "Lung Cancer Panel": genes = sorted(all_genes & set(self.lung_panel.keys()))
        elif mode == "Pan-Cancer Drivers": genes = sorted(all_genes & set(PAN_CANCER_DRIVERS))
        elif mode == "Custom Gene List..." and self.custom_genes: genes = sorted(all_genes & set(self.custom_genes))
        else: genes = sorted(all_genes)
        self.gene_var.set("Select Gene"); self._set_menu(self.gene_menu, self.gene_var, genes, self._on_gene_select)

    def _load_typed_gene(self):
        g = self.search_var.get().strip().upper()
        if g in self.trans_per_gene:
            self.gene_var.set(g); self._on_gene_select(g)
        else:
            messagebox.showwarning("Gene Not Found", f"'{g}' was not found in GRCh38 transcripts.")

    def _on_gene_select(self, gene):
        txs = self.trans_per_gene.get(gene, [])
        self.tx_var.set(txs if txs else "Select Transcript")
        self._set_menu(self.tx_menu, self.tx_var, txs, self._on_tx_select)
        if txs: self._on_tx_select(txs)

    def _on_tx_select(self, tx):
        gene = self.gene_var.get()
        if tx not in self.mrna_data: return
        meta = self.mrna_data[tx]
        try: self.current_chrom_seq = load_chrom_sequence(self.fasta_dir, meta["chrom"])
        except FileNotFoundError as exc: messagebox.showerror("Missing FASTA", str(exc)); return
        res = extract_and_mutate(self.current_chrom_seq, meta, self.cds_data.get(tx, [])); self.last_result = res
        self._populate_boxes(self.left_boxes, res["wt_mrna"], res["wt_cds"], res["wt_prot"])
        self._populate_boxes(self.right_boxes, res["mut_mrna"], res["mut_cds"], res["mut_prot"])
        self.all_variants = get_gene_variants(self.vcf_path, gene, meta["chrom"], meta["start"], meta["end"])
        self._apply_variant_filter()
        self.impact_var.set(f"Functional Impact: Reference | CDS GC%: {res['wt_gc']}% | Protein Length: {len(res['wt_prot']):,} aa")
        self.status_var.set(f"{gene} ({tx}) | Chr {meta['chrom']} ({meta['strand']}) | mRNA: {len(res['wt_mrna']):,} bp | CDS: {len(res['wt_cds']):,} bp | Total ClinVar Variants: {len(self.all_variants)}")

    def _apply_variant_filter(self):
        flt = self.filter_var.get()
        if flt == "Pathogenic / Likely": self.filtered_variants = [v for v in self.all_variants if "pathogenic" in v["clnsig"].lower()]
        elif flt == "Drug Response": self.filtered_variants = [v for v in self.all_variants if "drug" in v["clnsig"].lower()]
        elif flt == "Uncertain (VUS)": self.filtered_variants = [v for v in self.all_variants if "uncertain" in v["clnsig"].lower()]
        else: self.filtered_variants = list(self.all_variants)
        self.variant_lookup = {v["label"]: v for v in self.filtered_variants}
        labels = [v["label"] for v in self.filtered_variants]
        self.mut_var.set(labels if labels else "No matching variants")
        self._set_menu(self.mut_menu, self.mut_var, labels, self._on_mut_select)
        if labels: self._on_mut_select(labels)

    def _on_mut_select(self, label):
        var = self.variant_lookup.get(label)
        if not var: return
        tx = self.tx_var.get()
        res = extract_and_mutate(self.current_chrom_seq, self.mrna_data[tx], self.cds_data.get(tx, []), var); self.last_result = res
        self._populate_boxes(self.right_boxes, res["mut_mrna"], res["mut_cds"], res["mut_prot"], res["mut_mrna_idx"])
        if res["mut_mrna_idx"] is not None:
            pos = res["mut_mrna_idx"]
            self.left_boxes["mrna"].tag_remove("mut", "1.0", tk.END); self.left_boxes["mrna"].tag_add("mut", f"1.{pos}", f"1.{pos + 1}")
            self.left_boxes["mrna"].see(f"1.{pos}"); self.right_boxes["mrna"].see(f"1.{pos}")
        for i, (wt_aa, mut_aa) in enumerate(zip(res["wt_prot"], res["mut_prot"])):
            if wt_aa != mut_aa: self.right_boxes["prot"].tag_add("mut", f"1.{i}", f"1.{i + 1}")
        if res["impact"]["first_diff_idx"] is not None: self.right_boxes["prot"].see(f"1.{res['impact']['first_diff_idx']}")
        imp = res["impact"]
        self.impact_var.set(f"Impact: {imp['effect']} ({imp['aa_change']}) | Protein Identity: {imp['identity_pct']}% | CDS GC%: {res['wt_gc']}% to {res['mut_gc']}%")
        self.status_var.set(f"Selected: {var['hgvs']} | {var['clnsig']} | Disease: {var['disease']}")

    def _export_fasta(self):
        if not self.last_result: messagebox.showinfo("Export FASTA", "Select a gene and transcript first."); return
        gene, tx = self.gene_var.get(), self.tx_var.get(); out_fa = self.export_dir / f"{gene}_{tx}_sequences.fasta"; r = self.last_result
        out_fa.write_text(f"{chr(62)}{gene}|{tx}|WT_mRNA\n{r['wt_mrna']}\n{chr(62)}{gene}|{tx}|MUT_mRNA\n{r['mut_mrna']}\n{chr(62)}{gene}|{tx}|WT_CDS\n{r['wt_cds']}\n{chr(62)}{gene}|{tx}|MUT_CDS\n{r['mut_cds']}\n{chr(62)}{gene}|{tx}|WT_Protein\n{r['wt_prot']}\n{chr(62)}{gene}|{tx}|MUT_Protein\n{r['mut_prot']}\n")
        messagebox.showinfo("Export Complete", f"Saved FASTA sequences to:\n{out_fa}")

    def _export_csv(self):
        if not self.all_variants: messagebox.showinfo("Export CSV", "No ClinVar variants loaded for the current transcript."); return
        gene, tx = self.gene_var.get(), self.tx_var.get(); out_csv = self.export_dir / f"{gene}_{tx}_clinvar_variants.csv"
        with open(out_csv, "w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=["pos", "rsid", "ref", "alt", "hgvs", "clnsig", "disease"])
            writer.writeheader()
            for v in self.all_variants: writer.writerow({k: v[k] for k in writer.fieldnames})
        messagebox.showinfo("Export Complete", f"Saved {len(self.all_variants)} variants to:\n{out_csv}")

    @staticmethod
    def _populate_boxes(boxes, mrna, cds, prot, mut_idx=None):
        for key, seq in [("mrna", mrna), ("cds", cds), ("prot", prot)]:
            boxes[key].delete("1.0", tk.END); boxes[key].insert(tk.END, seq)
        if mut_idx is not None: boxes["mrna"].tag_add("mut", f"1.{mut_idx}", f"1.{mut_idx + 1}")
