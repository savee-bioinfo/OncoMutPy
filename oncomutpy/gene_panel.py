import re
from pathlib import Path

PAN_CANCER_DRIVERS = [
    "TP53", "KRAS", "EGFR", "BRAF", "PIK3CA", "PTEN", "APC", "BRCA1", "BRCA2",
    "RB1", "ALK", "ROS1", "RET", "MET", "ERBB2", "IDH1", "IDH2", "FLT3",
    "NPM1", "VHL", "CTNNB1", "SMAD4", "CDKN2A", "STK11", "KEAP1", "NF1",
    "ARID1A", "SMARCA4", "ATM", "CHEK2", "PALB2", "NRAS", "HRAS", "KIT",
    "PDGFRA", "FGFR2", "FGFR3", "JAK2", "JAK3", "MYC", "CCND1", "MDM2"
]

def load_lung_cancer_panel(filepath: str | Path) -> dict[str, dict]:
    path = Path(filepath)
    if not path.exists():
        return {}
    raw_text = path.read_text(encoding="utf-8")
    tokens = re.findall(r"([A-Z0-9-]+)\s*((?:\([^)]*\)\s*)*)", raw_text)
    panel = {}
    for symbol, notes in tokens:
        if symbol in {"->JAK", "3"}:
            symbol = "JAK3"
        strand = "-" if "(-)" in notes else ("+" if "(+)" in notes else "?")
        panel[symbol] = {"symbol": symbol, "strand_hint": strand, "raw_annotation": notes.strip() or "Lung panel"}
    return panel

def load_custom_gene_list(filepath: str | Path) -> list[str]:
    text = Path(filepath).read_text(encoding="utf-8")
    tokens = re.findall(r"\b[A-Z][A-Z0-9-]{1,14}\b", text.upper())
    return sorted(set(tokens))
