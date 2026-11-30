# OncoMutPy v4.0 — Genome-Wide Mutation, Sequence & 3D Structural Discovery Workbench (SAATK)

**OncoMutPy** (evolved from the M.Sc. Bioinformatics thesis *Stand Alone Alignment ToolKit — SAATK*) is a zero-dependency Python bioinformatics platform for **GRCh38 transcript-level mutation modeling, clinical variant triage, biophysical impact scoring, 3D AlphaFold visualization, and multi-omics therapeutic discovery**.

Built exclusively on the **Python Standard Library** (`sqlite3`, `http.server`, `urllib`, `tkinter`, `json`, `csv`), it indexes the entire human protein-coding genome (**19,393 genes / 66,970 canonical RefSeq transcripts**) alongside a local **SQLite-indexed ClinVar database** and live **UniProt, KEGG, Reactome, ChEMBL, AlphaFold DB, and PubMed** REST APIs.

---

## Key Capabilities

### 1. Genome-Wide GRCh38 Sequence & Strand-Aware Splicing Engine (`gff_builder.py`, `seq_engine.py`)
* **Full Human Genome Coverage:** Indexes all **19,393 protein-coding genes** and **66,970 `NM_` RefSeq transcripts** across primary chromosomes (`Chr 1–22, X, Y`).
* **Strand-Accurate Exon Splicing:** Automatically handles forward (`+`) and reverse-complement (`-`) transcripts, splices coding exons (`CDS`), injects SNVs/indels, and translates intact Wild-Type vs. Mutant proteins.
* **Synchronized 6-Panel Sequence Highlighting:** Highlights the exact mutated nucleotide (`mRNA`), altered 3-bp codon (`CDS`), and substituted/truncated residues (`Protein`) with automatic viewport centering.

### 2. High-Speed Clinical Variant Triage (`vcf_parser.py` + `clinvar.db`)
* Converts multi-gigabyte NCBI `clinvar.vcf` releases into an indexed **SQLite database (`clinvar.db`)** for millisecond-latency queries.
* Filters variants by **Clinical Significance** (*Pathogenic / Likely Pathogenic*, *Drug Response*, *Uncertain Significance / VUS*) and exports full gene variant tables to **CSV** and sequence alignments to **FASTA**.

### 3. Quantitative Protein Biophysics & Novel Mutation Simulator (`advanced_bio.py`)
* **Custom Variant Simulator (`c.524G>A`):** Simulates novel or uncharacterized coding mutations not yet cataloged in ClinVar.
* **Biophysical Impact Metrics:** Computes **BLOSUM62 substitution scores**, **polarity/charge shifts**, **molecular weight deltas (ΔDa)**, **Protein Sequence Identity (%)**, and **CDS GC% shifts**.

### 4. Multi-Database Integration & Interactive 3D Structure Viewer (`bio_apis.py`, `web_app.py`)
* **3D AlphaFold Protein Structure (`3Dmol.js`):** Renders interactive 3D protein ribbon models directly from AlphaFold DB with the mutated amino acid highlighted as a 3D red sphere/stick.
* **Multi-Database Annotation:** Aggregates **UniProt** functional summaries, **KEGG & Reactome** signaling pathways, **ChEMBL / DrugBank** targeted therapies (with clinical trial phases), and **NCBI PubMed** literature.
* **Multi-Gene Batch Cohort Analyzer:** Scans custom gene cohorts (e.g., `TP53, BRAF, EGFR, BRCA1, KRAS, CFTR`) simultaneously for pathogenic and pharmacogenomic burden.

---

## System Architecture

```text
OncoMutPy/
├── main.py                  # Unified CLI entry point (--build, --web, GUI)
├── oncomutpy/
│   ├── __init__.py
│   ├── gff_builder.py       # NCBI GRCh38 GFF parser -> JSON transcript & CDS maps
│   ├── vcf_parser.py        # ClinVar VCF/SQLite clinical variant query engine
│   ├── seq_engine.py        # Strand-aware mRNA/CDS splicing, translation & impact classifier
│   ├── advanced_bio.py      # BLOSUM62 scoring, physicochemical shifts & custom cDNA parser
│   ├── bio_apis.py          # Live REST connectors (UniProt, KEGG, Reactome, ChEMBL, AlphaFold, PubMed)
│   ├── gene_panel.py        # Cohort definitions (All 19,393 Genes, Pan-Cancer, Lung Cancer)
│   ├── web_app.py           # Zero-dependency Web Workbench & local PDB/3Dmol proxy
│   └── gui.py               # Native Tkinter desktop interface
├── data/                    # GRCh38 GFF, FASTA, ClinVar SQLite DB & JSON indexes (git-ignored)
├── exports/                 # Generated Wild-Type/Mutant FASTA & ClinVar CSV reports
└── backups/v3_stable/       # Archived v3.0 release snapshot
```

---

## Quick Start

### 1. Prerequisites
* **Python 3.10+** (uses Python standard library only—no external `pip` packages required).
* Download NCBI **GRCh38** reference files into `data/`:
  * `GRCh38_latest_genomic.gff` (from NCBI RefSeq GRCh38)
  * `fasta/GRCh38_latest_genomic.fna` (from NCBI RefSeq GRCh38)
  * `clinvar.vcf` (from NCBI ClinVar GRCh38)

### 2. Build Reference Indexes (First-Time Setup)
```bash
python3 main.py --build
```

### 3. Launch the Interactive Web Workbench
```bash
python3 main.py --web
```
Open **`http://127.0.0.1:8000`** in your browser to explore genes, simulate novel mutations (`c.524G>A`), inspect 3D AlphaFold structures, and export FASTA/CSV reports.

---

## ## Academic Attribution and Development

OncoMutPy originated from my M.Sc. Bioinformatics thesis project, *Stand Alone Alignment ToolKit (SAATK)*, developed at **Vels Institute of Science, Technology & Advanced Studies (VISTAS), Chennai, India**, in 2024, with an initial focus on lung cancer mutation analysis.

The original thesis project has since been independently extended and developed into **OncoMutPy v4.0**, with expanded capabilities for genome-wide transcript-level mutation modelling, clinical variant analysis, protein biophysical assessment, 3D structural visualization and multi-database annotation.

**Developer:** Saveetha K  
**Academic Institution:** VISTAS, Chennai, India  
**Academic Origin:** M.Sc. Bioinformatics Thesis Project (2024)  
**Current Development:** Independently maintained and extended by the developer.
