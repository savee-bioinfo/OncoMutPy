import re

AA_PROPS = {
    "A": ("Nonpolar", "Neutral", 89.1), "R": ("Basic", "Positive (+)", 174.2),
    "N": ("Polar", "Neutral", 132.1),   "D": ("Acidic", "Negative (-)", 133.1),
    "C": ("Polar", "Neutral", 121.2),   "Q": ("Polar", "Neutral", 146.2),
    "E": ("Acidic", "Negative (-)", 147.1), "G": ("Nonpolar", "Neutral", 75.1),
    "H": ("Basic", "Positive (+)", 155.2), "I": ("Nonpolar", "Neutral", 131.2),
    "L": ("Nonpolar", "Neutral", 131.2), "K": ("Basic", "Positive (+)", 146.2),
    "M": ("Nonpolar", "Neutral", 149.2), "F": ("Aromatic", "Neutral", 165.2),
    "P": ("Nonpolar", "Neutral", 115.1), "S": ("Polar", "Neutral", 105.1),
    "T": ("Polar", "Neutral", 119.1),   "W": ("Aromatic", "Neutral", 204.2),
    "Y": ("Aromatic", "Neutral", 181.2), "V": ("Nonpolar", "Neutral", 117.1),
    "*": ("Stop", "Terminator", 0.0),
}

BLOSUM62_PAIRS = {
    ("A","S"):1,("A","T"):0,("A","G"):0,("A","V"):0,("R","K"):2,("R","Q"):1,("R","H"):0,
    ("N","D"):1,("N","S"):1,("N","H"):1,("D","E"):2,("C","S"):-1,("Q","E"):2,("Q","K"):1,
    ("G","A"):0,("G","S"):0,("H","Y"):2,("H","N"):1,("I","V"):3,("I","L"):2,("I","M"):1,
    ("L","M"):2,("L","V"):1,("L","F"):0,("K","Q"):1,("F","Y"):3,("F","W"):1,("S","T"):1,
    ("W","Y"):2,("V","M"):1,
}

def blosum62_score(a: str, b: str) -> int:
    if a == b:
        return 5
    if "*" in (a, b):
        return -4
    return BLOSUM62_PAIRS.get((a, b), BLOSUM62_PAIRS.get((b, a), -2))

def analyze_biophysics(wt_prot: str, mut_prot: str) -> dict:
    idx = next((i for i, (a, b) in enumerate(zip(wt_prot, mut_prot)) if a != b), None)
    if idx is None:
        return {"score": "N/A", "shift": "No amino acid change", "severity": "Benign / Neutral", "res_num": None}
    wt_aa, mut_aa = wt_prot[idx], mut_prot[idx]
    b_score = blosum62_score(wt_aa, mut_aa)
    p1, c1, w1 = AA_PROPS.get(wt_aa, ("Unknown", "Neutral", 0.0))
    p2, c2, w2 = AA_PROPS.get(mut_aa, ("Unknown", "Neutral", 0.0))
    dw = round(w2 - w1, 1)
    shift = f"{wt_aa} ({p1}, {c1}) -> {mut_aa} ({p2}, {c2}) | ΔMass: {dw:+.1f} Da"
    if mut_aa == "*" or len(wt_prot) != len(mut_prot):
        sev = "High (Truncating / Frameshift)"
    elif b_score <= -2 or c1 != c2:
        sev = "Deleterious (Radical Substitution)"
    elif b_score <= 0 or p1 != p2:
        sev = "Moderate (Polarity/Size Shift)"
    else:
        sev = "Tolerated (Conservative)"
    return {"score": b_score, "shift": shift, "severity": sev, "res_num": idx + 1}

def parse_custom_cdna(custom_str: str, mrna_meta: dict, cds_exons: list[dict]) -> dict | None:
    """Converts coding HGVS like 'c.524G>A' into genomic coordinates for live simulation."""
    m = re.match(r"^c\.(\d+)([ACGT])>([ACGT])$", custom_str.strip().upper().replace("C.", "c."))
    if not m or not cds_exons:
        return None
    c_pos, ref, alt = int(m.group(1)), m.group(2), m.group(3)
    strand = mrna_meta["strand"]
    ordered_exons = list(reversed(cds_exons)) if strand == "-" else list(cds_exons)
    acc = 0
    for ex in ordered_exons:
        es, ee = int(ex["start"]), int(ex["end"])
        ex_len = ee - es + 1
        if acc + ex_len >= c_pos:
            offset = c_pos - acc - 1
            g_pos = (ee - offset) if strand == "-" else (es + offset)
            comp = str.maketrans("ACGT", "TGCA")
            g_ref = ref.translate(comp) if strand == "-" else ref
            g_alt = alt.translate(comp) if strand == "-" else alt
            return {
                "pos": g_pos, "ref": g_ref, "alt": g_alt, "rsid": "Custom",
                "hgvs": f"c.{c_pos}{ref}>{alt}", "clnsig": "Custom Simulation",
                "disease": "User-defined novel variant", "label": f"c.{c_pos}{ref}>{alt} | Custom Simulation",
            }
        acc += ex_len
    return None
