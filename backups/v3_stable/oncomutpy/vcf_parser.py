from pathlib import Path

CLNSIG_MAP = {
    "0": "Uncertain significance", "1": "Not provided", "2": "Benign",
    "3": "Likely benign", "4": "Likely pathogenic", "5": "Pathogenic",
    "6": "Drug response", "7": "Histocompatibility", "255": "Other",
}

def decode_clnsig(raw: str) -> str:
    parts = [p.strip() for p in raw.replace("|", ",").split(",") if p.strip()]
    decoded = [CLNSIG_MAP.get(p, p.replace("_", " ")) for p in parts]
    return " / ".join(dict.fromkeys(decoded)) or "Not provided"

def get_gene_variants(vcf_path: str | Path, gene: str, chrom: str, start: int, end: int) -> list[dict]:
    path = Path(vcf_path)
    if not path.exists():
        return []
    variants = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            v_chrom, pos_s, rsid, ref, alt_raw, _, _, info_str = cols[:8]
            if v_chrom.replace("chr", "") != str(chrom):
                continue
            pos = int(pos_s)
            if not (start <= pos <= end):
                continue
            info = dict(item.split("=", 1) for item in info_str.split(";") if "=" in item)
            genes = [g.partition(":")[0].strip() for g in info.get("GENEINFO", "").split("|") if g]
            if gene not in genes:
                continue
            alt = alt_raw.partition(",")[0]
            hgvs_raw = info.get("CLNHGVS", f"g.{pos}{ref}>{alt}").partition(",")[0]
            hgvs = hgvs_raw.rpartition(":")[2] or hgvs_raw
            clnsig = decode_clnsig(info.get("CLNSIG", "1"))
            disease = (info.get("CLNDN") or info.get("CLNDBN") or "Unspecified").replace("_", " ")
            variants.append({
                "pos": pos, "ref": ref, "alt": alt, "rsid": rsid,
                "hgvs": hgvs, "clnsig": clnsig, "disease": disease,
                "label": f"{hgvs} | {clnsig} | {disease[:32]}"
            })
    return variants
