import json
import socket
import ssl
import urllib.parse
import urllib.request
from functools import lru_cache

_orig_getaddrinfo = socket.getaddrinfo
def _ipv4_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    return _orig_getaddrinfo(host, port, socket.AF_INET, type, proto, flags)
socket.getaddrinfo = _ipv4_getaddrinfo

_SSL_CTX = ssl._create_unverified_context()

def _api_get(host: str, path: str, params: dict | None = None, timeout: int = 12):
    query = urllib.parse.urlencode(params) if params else ""
    url = urllib.parse.urlunparse(("https", host, path, "", query, ""))
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "OncoMutPy/4.0"})
        with urllib.request.urlopen(req, timeout=timeout, context=_SSL_CTX) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except Exception:
        return None

@lru_cache(maxsize=64)
def fetch_alphafold_pdb(uniprot_id: str) -> str:
    if not uniprot_id or uniprot_id == "-":
        return ""
    meta = _api_get("alphafold.ebi.ac.uk", f"/api/prediction/{uniprot_id}")
    pdb_url = meta[0].get("pdbUrl", "") if isinstance(meta, list) and meta else ""
    if not pdb_url:
        pdb_url = f"https://ebi.ac.uk{uniprot_id}-F1-model_v4.pdb"
    try:
        req = urllib.request.Request(pdb_url, headers={"User-Agent": "OncoMutPy/4.0"})
        with urllib.request.urlopen(req, timeout=15, context=_SSL_CTX) as resp:
            return resp.read().decode("utf-8", errors="ignore")
    except Exception:
        return ""

@lru_cache(maxsize=128)
def fetch_gene_integrations(gene: str) -> dict:
    result = {
        "protein_name": "Unavailable",
        "uniprot_id": "-",
        "function": "No functional summary retrieved.",
        "pathways": [],
        "drugs": [],
        "papers": [],
    }
    mg = _api_get("mygene.info", "/v3/query", {
        "q": f"symbol:{gene}",
        "species": "human",
        "fields": "name,uniprot.Swiss-Prot,summary,pathway.kegg,pathway.reactome",
        "size": 1,
    })
    hits = mg.get("hits", []) if isinstance(mg, dict) else []
    if hits:
        hit = hits.pop(0)
        result["protein_name"] = hit.get("name", gene).title()
        up = hit.get("uniprot", {}).get("Swiss-Prot", "-")
        result["uniprot_id"] = up if isinstance(up, str) else (up.pop(0) if up else "-")
        if hit.get("summary"):
            s = hit["summary"]
            result["function"] = s[:480] + ("..." if len(s) > 480 else "")
        pw = hit.get("pathway", {})
        for label, key in [("KEGG", "kegg"), ("Reactome", "reactome")]:
            items = pw.get(key, [])
            if isinstance(items, dict):
                items = [items]
            for it in items[:5]:
                result["pathways"].append(f"[{label}] {it.get('name', '')} ({it.get('id', '')})")

    if result["uniprot_id"] != "-":
        up_data = _api_get("rest.uniprot.org", f"/uniprotkb/{result['uniprot_id']}.json")
        if isinstance(up_data, dict):
            for c in up_data.get("comments", []):
                if c.get("commentType") == "FUNCTION" and c.get("texts"):
                    txt = c["texts"].pop(0).get("value", "")
                    if txt:
                        result["function"] = txt[:480] + ("..." if len(txt) > 480 else "")
                    break

        # Query ChEMBL target & mechanism API directly for approved/clinical drugs
        t_res = _api_get("www.ebi.ac.uk", "/chembl/api/data/target.json", {
            "target_components__accession": result["uniprot_id"],
            "format": "json",
        })
        targets = t_res.get("targets", []) if isinstance(t_res, dict) else []
        seen = set()
        for t in targets[:2]:
            t_id = t.get("target_chembl_id")
            if not t_id:
                continue
            m_res = _api_get("www.ebi.ac.uk", "/chembl/api/data/mechanism.json", {
                "target_chembl_id": t_id,
                "format": "json",
            })
            mechs = m_res.get("mechanisms", []) if isinstance(m_res, dict) else []
            for m in mechs:
                cid = m.get("molecule_chembl_id")
                act = m.get("mechanism_of_action", "")
                if cid and cid not in seen:
                    seen.add(cid)
                    mol = _api_get("www.ebi.ac.uk", f"/chembl/api/data/molecule/{cid}.json")
                    name = mol.get("pref_name") if isinstance(mol, dict) else cid
                    phase = mol.get("max_phase", "") if isinstance(mol, dict) else ""
                    if name:
                        tag = f" [Phase {int(float(phase))}]" if phase else ""
                        result["drugs"].append(f"{name}{tag} — {act}" if act else f"{name}{tag}")
                    if len(result["drugs"]) >= 8:
                        break

    es = _api_get("eutils.ncbi.nlm.nih.gov", "/entrez/eutils/esearch.fcgi", {
        "db": "pubmed",
        "term": f"{gene}[Title/Abstract] AND (mutation[Title/Abstract] OR variant[Title/Abstract] OR therapy[Title/Abstract])",
        "retmax": 4,
        "sort": "pub+date",
        "retmode": "json",
    })
    pmids = es.get("esearchresult", {}).get("idlist", []) if isinstance(es, dict) else []
    if pmids:
        esum = _api_get("eutils.ncbi.nlm.nih.gov", "/entrez/eutils/esummary.fcgi", {
            "db": "pubmed",
            "id": ",".join(pmids),
            "retmode": "json",
        })
        rmap = esum.get("result", {}) if isinstance(esum, dict) else {}
        for pid in pmids:
            art = rmap.get(pid, {})
            if art.get("title"):
                result["papers"].append({
                    "pmid": pid,
                    "title": art["title"],
                    "journal": f"{art.get('source', '')} ({art.get('pubdate', '')[:4]})",
                })
    return result
