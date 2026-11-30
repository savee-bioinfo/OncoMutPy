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
        req = urllib.request.Request(url, headers={"User-Agent": "OncoMutPy/3.0"})
        with urllib.request.urlopen(req, timeout=timeout, context=_SSL_CTX) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except Exception as exc:
        print(f"[API warning] {url} -> {exc}")
        return None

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
        "q": f"symbol:{gene}", "species": "human",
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

        mc = _api_get("mychem.info", "/v1/query", {
            "q": f"drugcentral.bioactivity.uniprot_id:{result['uniprot_id']} OR drugbank.targets.uniprot:{result['uniprot_id']}",
            "fields": "drugcentral.synonyms,drugbank.name,chembl.pref_name,chembl.max_phase",
            "size": 10,
        })
        dhits = mc.get("hits", []) if isinstance(mc, dict) else []
        seen = set()
        for h in dhits:
            ch = h.get("chembl", {})
            syns = h.get("drugcentral", {}).get("synonyms", [])
            first_syn = syns if isinstance(syns, str) else (syns.pop(0) if syns else None)
            dname = h.get("drugbank", {}).get("name") or ch.get("pref_name") or first_syn
            phase = ch.get("max_phase", "")
            if dname and str(dname).upper() not in seen:
                seen.add(str(dname).upper())
                result["drugs"].append(f"{dname} (Phase {phase})" if phase else str(dname))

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
