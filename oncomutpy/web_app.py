import csv, html, io, json, re, traceback, urllib.parse
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from .advanced_bio import analyze_biophysics, parse_custom_cdna
from .bio_apis import fetch_alphafold_pdb, fetch_gene_integrations
from .gene_panel import PAN_CANCER_DRIVERS, load_lung_cancer_panel
from .seq_engine import extract_and_mutate, load_chrom_sequence
from .vcf_parser import get_gene_variants

def _first(qs: dict, key: str, default: str) -> str:
    vals = qs.get(key)
    return vals.pop(0) if vals else default

def run_web_server(data_dir: Path, port: int = 8000):
    trans_per_gene = json.loads((data_dir / "trans_per_gene.json").read_text())
    mrna_data = json.loads((data_dir / "mrna_final_data.json").read_text())
    cds_data = json.loads((data_dir / "cds_final_data.json").read_text())
    lung_panel = load_lung_cancer_panel(data_dir / "genes_list.json")
    vcf_path, fasta_dir = data_dir / "clinvar.vcf", data_dir / "fasta"
    variant_cache = {}

    def get_cached_variants(gene, meta):
        key = (gene, meta["chrom"], meta["start"], meta["end"])
        if key not in variant_cache:
            variant_cache[key] = get_gene_variants(vcf_path, gene, meta["chrom"], meta["start"], meta["end"])
        return variant_cache[key]

    def highlight_seq(seq: str, idx: int | None, tag_id: str = "mut-pos", span: int = 1):
        if idx is None or not (0 <= idx < len(seq)):
            return html.escape(seq)
        end = min(len(seq), idx + max(1, span))
        return f"{html.escape(seq[:idx])}<mark class='mut-nt' id='{tag_id}'>{html.escape(seq[idx:end])}</mark>{html.escape(seq[end:])}"

    def highlight_cds_diff(wt_cds: str, mut_cds: str):
        first_nt = next((i for i, (a, b) in enumerate(zip(wt_cds, mut_cds)) if a != b), None)
        if first_nt is None and len(wt_cds) != len(mut_cds):
            first_nt = min(len(wt_cds), len(mut_cds))
        if first_nt is None:
            return html.escape(wt_cds), html.escape(mut_cds), None
        codon_start = (first_nt // 3) * 3
        wt_hl = highlight_seq(wt_cds, codon_start, "wt-cds-mut", span=3)
        mut_hl = highlight_seq(mut_cds, codon_start, "mut-cds-mut", span=max(3, abs(len(mut_cds) - len(wt_cds)) + 3))
        return wt_hl, mut_hl, codon_start

    def highlight_prot_diff(wt: str, mut: str):
        wt_out, mut_out, first = [], [], True
        for a, b in zip(wt, mut):
            if a != b:
                wt_id = " id='wt-prot-mut'" if first else ""
                mut_id = " id='mut-prot-mut'" if first else ""
                first = False
                wt_out.append(f"<mark class='wt-aa'{wt_id}>{html.escape(a)}</mark>")
                mut_out.append(f"<mark class='mut-aa'{mut_id}>{html.escape(b)}</mark>")
            else:
                wt_out.append(html.escape(a)); mut_out.append(html.escape(b))
        if len(mut) > len(wt): mut_out.append(f"<mark class='mut-aa'>{html.escape(mut[len(wt):])}</mark>")
        elif len(wt) > len(mut): wt_out.append(f"<mark class='wt-aa'>{html.escape(wt[len(mut):])}</mark>")
        return "".join(wt_out), "".join(mut_out)

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            try:
                parsed = urllib.parse.urlparse(self.path)
                if parsed.path == "/pdb":
                    uid = _first(qs, "u", "")
                    pdb_txt = fetch_alphafold_pdb(uid)
                    self.send_response(200 if pdb_txt else 404); self.send_header("Content-Type", "text/plain"); self.end_headers(); self.wfile.write(pdb_txt.encode()); return
                if parsed.path == "/3dmol.js":
                    js_file = data_dir / "3Dmol-min.js"
                    body = js_file.read_bytes() if js_file.exists() else b""
                    self.send_response(200 if body else 404); self.send_header("Content-Type", "application/javascript"); self.end_headers(); self.wfile.write(body); return
                if parsed.path == "/favicon.ico":
                    self.send_response(204); self.end_headers(); return
                qs = urllib.parse.parse_qs(parsed.query)
                cohort = _first(qs, "cohort", "All Human Genes (19,393)")
                gene = _first(qs, "gene", "TP53").strip().upper()
                tx = _first(qs, "tx", "")
                sig = _first(qs, "sig", "Pathogenic / Likely")
                var_idx = int(_first(qs, "var", "0") or 0)
                custom_mut = _first(qs, "custom", "").strip()
                batch_in = _first(qs, "batch", "").strip()
                theme = _first(qs, "theme", "obsidian")
                dl = _first(qs, "dl", "")

                all_genes = set(trans_per_gene.keys())
                if cohort == "Lung Cancer Panel": genes = sorted(all_genes & set(lung_panel.keys()))
                elif cohort == "Pan-Cancer Drivers": genes = sorted(all_genes & set(PAN_CANCER_DRIVERS))
                else: genes = sorted(all_genes)

                if gene not in trans_per_gene: gene = "TP53" if "TP53" in trans_per_gene else next(iter(genes))
                txs = trans_per_gene.get(gene, [])
                if tx not in txs: tx = next(iter(txs))
                meta = mrna_data[tx]
                chrom_seq = load_chrom_sequence(fasta_dir, meta["chrom"])
                all_vars = get_cached_variants(gene, meta)

                if sig == "Pathogenic / Likely": f_vars = [v for v in all_vars if "pathogenic" in v["clnsig"].lower()]
                elif sig == "Drug Response": f_vars = [v for v in all_vars if "drug" in v["clnsig"].lower()]
                elif sig == "Uncertain (VUS)": f_vars = [v for v in all_vars if "uncertain" in v["clnsig"].lower()]
                else: f_vars = all_vars

                custom_var = parse_custom_cdna(custom_mut, meta, cds_data.get(tx, [])) if custom_mut else None
                sel_var = custom_var or (f_vars[var_idx] if (f_vars and 0 <= var_idx < len(f_vars)) else None)
                res = extract_and_mutate(chrom_seq, meta, cds_data.get(tx, []), sel_var)
                biophys = analyze_biophysics(res["wt_prot"], res["mut_prot"])

                if dl == "fasta":
                    body = f">{gene}|{tx}|WT_mRNA\n{res['wt_mrna']}\n>{gene}|{tx}|MUT_mRNA\n{res['mut_mrna']}\n>{gene}|{tx}|WT_CDS\n{res['wt_cds']}\n>{gene}|{tx}|MUT_CDS\n{res['mut_cds']}\n>{gene}|{tx}|WT_Protein\n{res['wt_prot']}\n>{gene}|{tx}|MUT_Protein\n{res['mut_prot']}\n"
                    self.send_response(200); self.send_header("Content-Type", "text/plain"); self.send_header("Content-Disposition", f"attachment; filename={gene}_{tx}.fasta"); self.end_headers(); self.wfile.write(body.encode()); return
                if dl == "csv":
                    buf = io.StringIO(); w = csv.DictWriter(buf, fieldnames=["pos", "rsid", "ref", "alt", "hgvs", "clnsig", "disease"]); w.writeheader()
                    for v in all_vars: w.writerow({k: v[k] for k in w.fieldnames})
                    self.send_response(200); self.send_header("Content-Type", "text/csv"); self.send_header("Content-Disposition", f"attachment; filename={gene}_{tx}_clinvar.csv"); self.end_headers(); self.wfile.write(buf.getvalue().encode()); return

                batch_rows = ""
                if batch_in:
                    b_genes = sorted(set(re.findall(r"\b[A-Z][A-Z0-9-]{1,14}\b", batch_in.upper())))[:25]
                    for bg_sym in b_genes:
                        if bg_sym in trans_per_gene:
                            b_tx = next(iter(trans_per_gene[bg_sym]))
                            b_meta = mrna_data[b_tx]
                            b_vars = get_cached_variants(bg_sym, b_meta)
                            p_cnt = sum(1 for v in b_vars if "pathogenic" in v["clnsig"].lower())
                            d_cnt = sum(1 for v in b_vars if "drug" in v["clnsig"].lower())
                            batch_rows += f"<tr><td><a href='?gene={bg_sym}&theme={theme}'><b>{bg_sym}</b></a></td><td>{b_tx}</td><td>Chr {b_meta['chrom']} ({b_meta['strand']})</td><td>{len(b_vars)}</td><td style='color:#ef4444;font-weight:700'>{p_cnt}</td><td style='color:#10b981'>{d_cnt}</td></tr>"

                wt_cds_hl, mut_cds_hl, codon_pos = highlight_cds_diff(res["wt_cds"], res["mut_cds"])
                wt_prot_hl, mut_prot_hl = highlight_prot_diff(res["wt_prot"], res["mut_prot"])
                wt_mrna_hl = highlight_seq(res["wt_mrna"], res["mut_mrna_idx"], "wt-mrna-mut", span=len(sel_var["ref"]) if sel_var else 1)
                mut_mrna_hl = highlight_seq(res["mut_mrna"], res["mut_mrna_idx"], "mut-mrna-mut", span=len(sel_var["alt"]) if sel_var else 1)
                bio = fetch_gene_integrations(gene)
                pw_html = "".join(f"<li>{html.escape(x)}</li>" for x in bio["pathways"]) or "<li>No pathway records</li>"
                dr_html = "".join(f"<li>{html.escape(x)}</li>" for x in bio["drugs"]) or "<li>No targeted drugs found</li>"
                pb_html = "".join(f"<li><a target='_blank' href='https://nih.gov{x['pmid']}/'>{html.escape(x['title'])}</a> <span>({html.escape(x['journal'])})</span></li>" for x in bio["papers"]) or "<li>No PubMed results</li>"

                c_opts = "".join(f"<option {'selected' if c==cohort else ''}>{c}</option>" for c in ["All Human Genes (19,393)", "Pan-Cancer Drivers", "Lung Cancer Panel"])
                g_opts = "".join(f"<option value='{g}'>" for g in genes)
                t_opts = "".join(f"<option {'selected' if t==tx else ''}>{t}</option>" for t in txs)
                s_opts = "".join(f"<option {'selected' if s==sig else ''}>{s}</option>" for s in ["Pathogenic / Likely", "All Variants", "Drug Response", "Uncertain (VUS)"])
                v_opts = "".join(f"<option value='{i}' {'selected' if (i==var_idx and not custom_var) else ''}>{html.escape(v['label'])}</option>" for i, v in enumerate(f_vars[:300])) or "<option value='0'>No variants</option>"
                imp = res["impact"]
                q_base = f"?cohort={urllib.parse.quote(cohort)}&gene={gene}&tx={tx}&sig={urllib.parse.quote(sig)}&var={var_idx}&theme={theme}"
                q_theme = f"?cohort={urllib.parse.quote(cohort)}&gene={gene}&tx={tx}&sig={urllib.parse.quote(sig)}&var={var_idx}&theme={'clinical' if theme=='obsidian' else 'obsidian'}"
                is_light = (theme == "clinical")
                bg, card_bg, seq_bg = ("#f4f7fb", "#ffffff", "#f8fafc") if is_light else ("#0f172a", "#1e293b", "#0b1120")
                fg, muted, border = ("#0f172a", "#475569", "#cbd5e1") if is_light else ("#f1f5f9", "#94a3b8", "#334155")
                af_url = f"/pdb?u={bio['uniprot_id']}" if bio['uniprot_id'] != '-' else ''
                res_num = biophys["res_num"] or 1
                page = f"""<!doctype html><html><head><meta charset='utf-8'><title>OncoMutPy v4.0 — Research Suite</title>
                <link href="https://googleapis.com" rel="stylesheet">
                <script src="/3dmol.js"></script>
                <style>:root{{--bg:{bg};--card:{card_bg};--seq:{seq_bg};--fg:{fg};--muted:{muted};--border:{border};--accent:#3b82f6}}
                body{{font-family:'Inter',sans-serif;background:var(--bg);color:var(--fg);margin:0;padding:16px}}
                .bar{{background:var(--card);border:1px solid var(--border);padding:12px;border-radius:12px;display:flex;flex-wrap:wrap;gap:8px;align-items:center}}
                select,input,textarea,button,a.btn{{font-family:'Inter',sans-serif;padding:7px 10px;border-radius:8px;border:1px solid var(--border);background:var(--seq);color:var(--fg);text-decoration:none;font-size:13px}}
                button,a.btn{{background:var(--accent);color:#fff;border:none;cursor:pointer;font-weight:600}} a.green{{background:#10b981}} a.ghost{{background:transparent;border:1px solid var(--border);color:var(--fg)}}
                .banner{{display:grid;grid-template-columns:1fr 1fr;gap:10px;background:var(--card);border:1px solid var(--border);border-left:4px solid #f59e0b;padding:10px 14px;margin-top:12px;border-radius:10px;font-family:'JetBrains Mono',monospace;font-size:12px}}
                .grid{{display:grid;grid-template-columns:1fr 1fr;gap:14px;margin-top:14px}}
                .card{{background:var(--card);border:1px solid var(--border);padding:14px;border-radius:12px}}
                .lbl{{font-size:11px;font-weight:700;color:var(--muted);margin:9px 0 4px 0;text-transform:uppercase}}
                .seq{{background:var(--seq);border:1px solid var(--border);padding:10px;border-radius:8px;height:135px;overflow:auto;font-family:'JetBrains Mono',monospace;font-size:12px;word-break:break-all;line-height:1.5}}
                mark.mut-nt,mark.mut-aa{{background:#ef4444;color:#fff;padding:1px 4px;border-radius:4px;font-weight:700}}
                mark.wt-aa{{background:#10b981;color:#fff;padding:1px 4px;border-radius:4px;font-weight:700}}
                table{{width:100%;border-collapse:collapse;font-size:12.5px;margin-top:8px}} th,td{{border-bottom:1px solid var(--border);padding:6px 8px;text-align:left}}
                ul{{margin:6px 0 0 18px;padding:0}} li{{margin-bottom:4px;font-size:12.5px}} a{{color:var(--accent);text-decoration:none}}</style></head><body>
                <form class='bar' method='get'><input type='hidden' name='theme' value='{theme}'><b style='color:var(--accent)'>OncoMutPy v4.0</b>
                <select name='cohort' onchange='this.form.submit()'>{c_opts}</select>
                <input name='gene' list='glist' value='{gene}' size='9'><datalist id='glist'>{g_opts}</datalist>
                <select name='tx' onchange='this.form.submit()'>{t_opts}</select>
                <select name='sig' onchange='this.form.submit()'>{s_opts}</select>
                <select name='var' onchange='this.form.submit()' style='max-width:260px'>{v_opts}</select>
                <input name='custom' value='{html.escape(custom_mut)}' size='11' placeholder='Novel e.g. c.524G>A'>
                <button type='submit'>Run</button><a class='btn green' href='{q_base}&dl=fasta'>FASTA</a><a class='btn' href='{q_base}&dl=csv'>CSV</a>
                <a class='btn ghost' href='{q_theme}'>Theme</a></form>
                <div class='banner'>
                  <div><b>{gene} ({tx})</b> | Chr {meta['chrom']} ({meta['strand']}) | Impact: <b>{imp['effect']} ({imp['aa_change']})</b> | Identity: {imp['identity_pct']}% | GC%: {res['wt_gc']}%&rarr;{res['mut_gc']}%</div>
                  <div><b>BLOSUM62:</b> {biophys['score']} | <b>Severity:</b> {biophys['severity']}<br><span style='color:#f59e0b'>{html.escape(biophys['shift'])}</span></div>
                </div>
                <div class='grid'>
                  <div class='card'><h3>Wild-Type (Reference)</h3><div class='lbl'>mRNA ({len(res['wt_mrna']):,} bp)</div><div class='seq'>{wt_mrna_hl}</div><div class='lbl'>CDS ({len(res['wt_cds']):,} bp)</div><div class='seq'>{wt_cds_hl}</div><div class='lbl'>Protein ({len(res['wt_prot']):,} aa)</div><div class='seq'>{wt_prot_hl}</div></div>
                  <div class='card'><h3>Mutant ({html.escape(sel_var['hgvs']) if sel_var else 'None'})</h3><div class='lbl'>mRNA ({len(res['mut_mrna']):,} bp)</div><div class='seq'>{mut_mrna_hl}</div><div class='lbl'>CDS ({len(res['mut_cds']):,} bp)</div><div class='seq'>{mut_cds_hl}</div><div class='lbl'>Protein ({len(res['mut_prot']):,} aa)</div><div class='seq'>{mut_prot_hl}</div></div>
                </div>
                <div class='grid'>
                  <div class='card'><h3>3D AlphaFold Structure (UniProt: {bio['uniprot_id']}) — Residue #{res_num} Highlighted in Red</h3>
                    <div id='viewer3d' style='height:270px;width:100%;position:relative;border-radius:8px;overflow:hidden;background:#020617'></div>
                    <p style='font-size:12.5px;margin:8px 0 4px 0'>{html.escape(bio['function'])}</p>
                    <div class='lbl'>Pathways</div><ul>{pw_html}</ul>
                  </div>
                  <div class='card'><h3>Multi-Gene Batch Cohort Analyzer</h3>
                    <form method='get'><input type='hidden' name='gene' value='{gene}'><input type='hidden' name='theme' value='{theme}'>
                    <textarea name='batch' rows='2' style='width:96%' placeholder='Paste gene list e.g. TP53, BRAF, EGFR, BRCA1, KRAS, CFTR'>{html.escape(batch_in)}</textarea><br>
                    <button type='submit' style='margin-top:6px'>Run Batch Scan</button></form>
                    {f"<table><tr><th>Gene</th><th>Transcript</th><th>Locus</th><th>Total</th><th>Pathogenic</th><th>Drug</th></tr>{batch_rows}</table>" if batch_rows else ""}
                    <div class='lbl' style='margin-top:12px'>Targeted Drugs</div><ul style='color:#10b981'>{dr_html}</ul>
                    <div class='lbl'>Recent Literature (PubMed)</div><ul>{pb_html}</ul>
                  </div>
                </div>
                <script>
                ['wt-mrna-mut','mut-mrna-mut','wt-cds-mut','mut-cds-mut','wt-prot-mut','mut-prot-mut'].forEach(id=>document.getElementById(id)?.scrollIntoView({{block:'center'}}));
                const box=document.getElementById('viewer3d');
                if('{bio['uniprot_id']}'==='-' || !window.$3Dmol){{
                  box.innerHTML='<div style="color:#94a3b8;padding:20px;font-family:monospace">3Dmol viewer unavailable or no UniProt ID</div>';
                }}else{{
                  let v=$3Dmol.createViewer('viewer3d',{{backgroundColor:'#020617'}});
                  fetch('/pdb?u={bio['uniprot_id']}').then(r=>r.text()).then(pdb=>{{
                    if(pdb.includes('ATOM')){{
                      v.addModel(pdb,'pdb');
                      v.setStyle({{}},{{cartoon:{{color:'#38bdf8'}}}});
                      v.setStyle({{resi:{res_num}}},{{stick:{{color:'#ef4444',radius:0.45}},sphere:{{color:'#ef4444',radius:1.0}}}});
                      v.zoomTo({{resi:{res_num}}});
                      v.render();
                    }}else{{
                      box.innerHTML='<div style="color:#f59e0b;padding:20px;font-family:monospace">No AlphaFold structure returned for {bio['uniprot_id']}</div>';
                    }}
                  }});
                }}
                </script></body></html>"""
                self.send_response(200); self.send_header("Content-Type", "text/html; charset=utf-8"); self.end_headers(); self.wfile.write(page.encode())
            except Exception:
                self.send_response(500); self.send_header("Content-Type", "text/plain"); self.end_headers(); self.wfile.write(traceback.format_exc().encode())

    HTTPServer.allow_reuse_address = True
    print(f"OncoMutPy v4.0 Research Suite running at: http://localhost:{port}")
    HTTPServer(("0.0.0.0", port), Handler).serve_forever()
