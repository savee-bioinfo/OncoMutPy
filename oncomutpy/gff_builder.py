import json
import re
from collections import defaultdict
from pathlib import Path

CONTIG_TO_CHROM = {
    "NC_000001": "1", "NC_000002": "2", "NC_000003": "3", "NC_000004": "4",
    "NC_000005": "5", "NC_000006": "6", "NC_000007": "7", "NC_000008": "8",
    "NC_000009": "9", "NC_000010": "10", "NC_000011": "11", "NC_000012": "12",
    "NC_000013": "13", "NC_000014": "14", "NC_000015": "15", "NC_000016": "16",
    "NC_000017": "17", "NC_000018": "18", "NC_000019": "19", "NC_000020": "20",
    "NC_000021": "21", "NC_000022": "22", "NC_000023": "X", "NC_000024": "Y",
}

def build_reference_jsons(gff_path: str | Path, out_dir: str | Path) -> None:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    trans_per_gene = defaultdict(list)
    gene_final_data, mrna_final_data = {}, {}
    cds_final_data = defaultdict(list)

    with open(gff_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            seqid, _, ftype, start_s, end_s, _, strand, phase, attr_str = cols[:9]
            acc, _, _ = seqid.partition(".")
            chrom = CONTIG_TO_CHROM.get(acc)
            if not chrom:
                continue
            start, end = int(start_s), int(end_s)
            attrs = dict(item.split("=", 1) for item in attr_str.split(";") if "=" in item)

            if ftype == "gene" and attrs.get("gene_biotype") == "protein_coding":
                gene = attrs.get("Name") or attrs.get("gene")
                if gene and gene not in gene_final_data:
                    gene_final_data[gene] = {"chrom": chrom, "start": start, "end": end, "strand": strand}
            elif ftype == "mRNA":
                gene, tx_id = attrs.get("gene"), attrs.get("transcript_id", "")
                if gene and tx_id.startswith("NM_"):
                    if tx_id not in trans_per_gene[gene]:
                        trans_per_gene[gene].append(tx_id)
                    mrna_final_data[tx_id] = {"gene": gene, "chrom": chrom, "start": start, "end": end, "strand": strand}
            elif ftype == "CDS":
                tx_id = attrs.get("transcript_id", "")
                if not tx_id.startswith("NM_"):
                    m = re.search(r"(NM_\d+(?:\.\d+)?)", attrs.get("Parent", ""))
                    tx_id = m.group(1) if m else ""
                if tx_id.startswith("NM_"):
                    cds_final_data[tx_id].append({"start": start, "end": end, "phase": int(phase) if phase.isdigit() else 0})

    valid_genes = {g: txs for g, txs in trans_per_gene.items() if g in gene_final_data}
    for tx_id in cds_final_data:
        cds_final_data[tx_id].sort(key=lambda x: x["start"])

    (out / "trans_per_gene.json").write_text(json.dumps(valid_genes, indent=2))
    (out / "gene_final_data.json").write_text(json.dumps(gene_final_data, indent=2))
    (out / "mrna_final_data.json").write_text(json.dumps(mrna_final_data, indent=2))
    (out / "cds_final_data.json").write_text(json.dumps(cds_final_data, indent=2))
    print(f"Indexed {len(valid_genes)} genes, {len(mrna_final_data)} transcripts, {len(cds_final_data)} CDS maps.")
