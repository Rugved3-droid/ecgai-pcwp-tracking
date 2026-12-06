"""Registry lookups (Crossref, NCBI E-utilities, DataCite) for candidate references. No personal data is sent."""
import sys, json, urllib.request, urllib.parse
UA = {"User-Agent": "reference-check/1.0 (academic manuscript; contact via repository)"}
def get(u):
    with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=30) as r: return json.loads(r.read().decode("utf-8"))
out = {}
for q in sys.argv[1:]:
    kind, val = q.split(":", 1)
    try:
        if kind == "cr":   # crossref bibliographic search
            it = get("https://api.crossref.org/works?rows=3&query.bibliographic=" + urllib.parse.quote(val))["message"]["items"]
            out[q] = [dict(doi=i.get("DOI"), title=(i.get("title") or [""])[0], year=(i.get("issued", {}).get("date-parts") or [[None]])[0][0], journal=(i.get("container-title") or [""])[0], first=(i.get("author") or [{}])[0].get("family")) for i in it]
        elif kind == "pmid":
            s = get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id={val}")["result"][val]
            out[q] = dict(title=s["title"], journal=s["fulljournalname"], date=s["pubdate"], first=s["authors"][0]["name"], doi=[a["value"] for a in s["articleids"] if a["idtype"] == "doi"])
        elif kind == "pmc":
            s = get(f"https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/?format=json&ids={val}")["records"][0]; out[q] = s
        elif kind == "doi":
            m = get("https://api.crossref.org/works/" + urllib.parse.quote(val))["message"]
            out[q] = dict(title=(m.get("title") or [""])[0], year=(m.get("issued", {}).get("date-parts") or [[None]])[0][0], journal=(m.get("container-title") or [""])[0], first=(m.get("author") or [{}])[0].get("family"))
        elif kind == "dc":
            m = get("https://api.datacite.org/dois/" + urllib.parse.quote(val))["data"]["attributes"]
            out[q] = dict(title=m["titles"][0]["title"], year=m["publicationYear"], publisher=m.get("publisher"), creators=[c.get("name") for c in m["creators"]][:3], version=m.get("version"))
    except Exception as e: out[q] = f"ERROR {e}"
print(json.dumps(out, indent=1, ensure_ascii=True))
