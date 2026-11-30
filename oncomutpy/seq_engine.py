from functools import lru_cache
from pathlib import Path

CHROM_TO_ACCESSION = {
    "1": "NC_000001", "2": "NC_000002", "3": "NC_000003", "4": "NC_000004",
    "5": "NC_000005", "6": "NC_000006", "7": "NC_000007", "8": "NC_000008",
    "9": "NC_000009", "10": "NC_000010", "11": "NC_000011", "12": "NC_000012",
    "13": "NC_000013", "14": "NC_000014", "15": "NC_000015", "16": "NC_000016",
    "17": "NC_000017", "18": "NC_000018", "19": "NC_000019", "20": "NC_000020",
    "21": "NC_000021", "22": "NC_000022", "X": "NC_000023", "Y": "NC_000024",
}

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L",
    "CTA": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S",
    "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
    "GCG": "A", "GCA": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N",
    "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]

def gc_content(seq: str) -> float:
    s = seq.upper()
    return round(100.0 * (s.count("G") + s.count("C")) / len(s), 2) if s else 0.0

def translate_cds(cds_seq: str) -> str:
    seq = cds_seq.upper()
    return "".join(CODON_TABLE.get(seq[i:i+3], "X") for i in range(0, len(seq) - 2, 3))

def classify_protein_effect(wt_cds: str, mut_cds: str, wt_prot: str, mut_prot: str) -> dict:
    len_diff = len(mut_cds) - len(wt_cds)
    first_diff = next((i for i, (a, b) in enumerate(zip(wt_prot, mut_prot)) if a != b), None)

    if len_diff != 0 and abs(len_diff) % 3 != 0:
        effect = f"Frameshift ({len_diff:+d} bp)"
        aa_change = f"p.{wt_prot[first_diff]}{first_diff+1}fs" if first_diff is not None else "Frameshift"
    elif len_diff != 0:
        effect = f"In-Frame Indel ({len_diff:+d} bp)"
        aa_change = f"p.pos{first_diff+1}_indel" if first_diff is not None else "In-Frame Indel"
    elif first_diff is None:
        effect = "Synonymous / Non-Coding (Silent)"
        aa_change = "p.="
    elif mut_prot[first_diff] == "*":
        effect = "Nonsense (Premature Stop)"
        aa_change = f"p.{wt_prot[first_diff]}{first_diff+1}*"
    else:
        effect = "Missense Substitution"
        aa_change = f"p.{wt_prot[first_diff]}{first_diff+1}{mut_prot[first_diff]}"

    max_len = max(len(wt_prot), len(mut_prot), 1)
    matches = sum(1 for a, b in zip(wt_prot, mut_prot) if a == b)
    identity = round(100.0 * matches / max_len, 2)
    return {"effect": effect, "aa_change": aa_change, "identity_pct": identity, "first_diff_idx": first_diff}

@lru_cache(maxsize=4)
def load_chrom_sequence(fasta_dir: str | Path, chrom: str) -> str:
    base = Path(fasta_dir)
    combined_fna = base / "GRCh38_latest_genomic.fna"
    target_acc = CHROM_TO_ACCESSION.get(str(chrom))
    if combined_fna.exists() and target_acc:
        seq_chunks, reading = [], False
        with open(combined_fna, "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith(">"):
                    if reading:
                        break
                    if line[1:].startswith(target_acc):
                        reading = True
                elif reading:
                    seq_chunks.append(line.strip())
        if seq_chunks:
            return "".join(seq_chunks).upper()
    raise FileNotFoundError(f"No FASTA sequence found for Chromosome {chrom} in {base}")

def extract_and_mutate(chrom_seq: str, mrna_meta: dict, cds_exons: list[dict], variant: dict | None = None) -> dict:
    m_start, m_end, strand = int(mrna_meta["start"]), int(mrna_meta["end"]), mrna_meta["strand"]
    genomic_slice = list(chrom_seq[m_start - 1 : m_end])
    mut_mrna_idx = None
    if variant:
        offset = int(variant["pos"]) - m_start
        ref, alt = variant["ref"].upper(), variant["alt"].upper()
        if 0 <= offset < len(genomic_slice):
            genomic_slice[offset : offset + len(ref)] = list(alt)
            mut_mrna_idx = (len(genomic_slice) - 1 - offset) if strand == "-" else offset

    mut_region = "".join(genomic_slice)
    wt_region = chrom_seq[m_start - 1 : m_end]
    wt_mrna = revcomp(wt_region) if strand == "-" else wt_region
    mut_mrna = revcomp(mut_region) if strand == "-" else mut_region

    wt_cds_parts, mut_cds_parts = [], []
    delta = len(mut_region) - len(wt_region)
    var_pos = int(variant["pos"]) if variant else -1
    for exon in cds_exons:
        es, ee = int(exon["start"]), int(exon["end"])
        wt_cds_parts.append(chrom_seq[es - 1 : ee])
        rel_s = es - m_start + (delta if var_pos < es and variant else 0)
        rel_e = ee - m_start + 1 + (delta if var_pos <= ee and variant else 0)
        mut_cds_parts.append(mut_region[max(0, rel_s) : max(0, rel_e)])

    if strand == "-":
        wt_cds = "".join(revcomp(p) for p in reversed(wt_cds_parts))
        mut_cds = "".join(revcomp(p) for p in reversed(mut_cds_parts))
    else:
        wt_cds, mut_cds = "".join(wt_cds_parts), "".join(mut_cds_parts)

    wt_prot, mut_prot = translate_cds(wt_cds), translate_cds(mut_cds)
    impact = classify_protein_effect(wt_cds, mut_cds, wt_prot, mut_prot)

    return {
        "wt_mrna": wt_mrna, "mut_mrna": mut_mrna, "mut_mrna_idx": mut_mrna_idx,
        "wt_cds": wt_cds, "mut_cds": mut_cds,
        "wt_prot": wt_prot, "mut_prot": mut_prot,
        "wt_gc": gc_content(wt_cds), "mut_gc": gc_content(mut_cds),
        "impact": impact,
    }
