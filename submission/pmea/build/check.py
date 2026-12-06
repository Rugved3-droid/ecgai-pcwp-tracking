"""Consistency check for the PMEA package.
1. Every number in manuscript.docx and supplementary.docx is traced: it is a numbers.json value (or a token of one),
   a listed constant of the design (with reason), or part of a citation/DOI/commit/date. Anything else is reported.
2. Set sizes in the text and figure 1 match results/step7_*.csv and results/phase3_h1.csv.
3. Claim scan: phrases that would exceed the narrow central claim.
Usage: python -I submission/pmea/build/check.py <project root>  -> submission/pmea/build/consistency_check.txt
"""
import json, re, sys
from pathlib import Path
from docx import Document
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
R = Path(sys.argv[1]); B = R / "submission/pmea/build"; N = json.load(open(B / "numbers.json", encoding="utf-8"))
def text(p):
    d = Document(p); t = [x.text for x in d.paragraphs]
    for tb in d.tables:
        for row in tb.rows: t += [c.text for c in row.cells]
    return "\n".join(t)
NUM = re.compile(r"(?<![A-Za-z0-9_/.\-])[−\-]?\d[\d,]*(?:\.\d+)?")
vals = set()
for v in N.values():
    for tok in NUM.findall(str(v)): vals.add(tok.replace("−", "-").replace(",", ""))
CONST = {  # design constants stated in the text, with source
 "0.5": "filter corner / display", "40": "filter corner", "500": "Hz", "250": "Hz", "512": "watch Hz", "10": "10-s windows; 10 mmHg", "12": "windows per state / 12-lead",
 "60": "±60 s", "120": "±120 s", "1": "count/order", "2": "count/order", "3": "≥3 windows / count", "4": "count / df", "5": "count", "6": "count", "7": "count", "8": "count", "9": "count",
 "0": "zero", "15": "PCWP threshold", "18": "PCWP threshold", "20": "mPAP threshold / 20%", "0.46": "teacher threshold", "0.54": "clean-window c", "0.82": "S8 c", "30": "HR limit / count",
 "180": "HR limit", "2000": "bootstrap", "10000": "permutations", "20261205": "seed", "20261206": "seed", "0.05": "alpha / benchmark", "0.10": "benchmark", "80": "power %",
 "26": "vasodilator procedures", "24": "candidate pairs", "73": "patients", "83": "procedures", "72": "H1 planned", "144": "strips", "22": "n / count", "2026": "year", "2023": "year",
 "2022": "year", "2021": "year", "2024": "year", "2025": "year", "2020": "year", "2019": "year", "2017": "year", "2016": "year", "2012": "year", "2011": "year", "2008": "year", "2007": "year",
 "2006": "year", "2005": "year", "2004": "year", "2018": "year", "2010": "year", "2000": "year", "1999": "year", "1983": "year", "1982": "year", "1956": "year",
 "99.9": "RHCNet fixture (reports/rhcnet_bug_note.md)", "28.9": "RHCNet fixture", "0.20": "RHCNet fixture mPAP Spearman", "5.6": "RHCNet fixture max diff ×10^-8", "1000": "PTB-XL fixture sample",
 "0.8513": "fixture", "0.6292": "fixture", "0.2787": "fixture", "0.7615": "fixture", "0.9374": "fixture", "0.9963": "fixture", "0.9917": "fixture", "0.9992": "fixture", "0.74": "fixture", "0.30": "fixture",
 "0.82": "fixture/S8", "2.4.1": "TF version", "2.10.1": "TF version", "1.0.3": "PTB-XL version", "1.0.0": "SCG-RHC version", "1.0": "version", "3.7": "h4_max",
 "21799": "PTB-XL ECGs (PhysioNet page)", "18869": "PTB-XL patients", "243": "SJLIFE pairs", "0.8": "CPO threshold W", "2.2": "CI threshold", "1.8": "CI threshold",
 "67": "AI v1 low-confidence strips (labels files)", "70": "AI re-read strips", "31": "labels changed", "47": "v2 low-confidence / V-paced labels", "64": "sinus labels", "23": "AF labels",
 "0.891": "dev 3", "0.895": "dev 3", "32": "PCs", "13": "month day", "11": "month day / count", "14": "count", "16": "count", "17": "count", "19": "count", "21": "count",
 "25": "mm/s", "128": "batch size", "4.0": "CC BY 4.0 / licence v1.0", "5.5": "Claude Opus 5.5", "1.5": "1.5 x IQR whisker", "0009": "ORCID", "246": "abstract word count (build)", "4293": "main word count (build)", "249": "abstract word count (final)", "3956": "main word count (final)", "100": "percent", "0.25": "", "27": "TRIPOD items", "5.8": "", "50": "", "870.1150": "FDA regulation", "155650": "handle", "1721.1": "handle",
}
fm = (R.resolve().parent / "ecg-cpo-papi/outputs/fm/fm_results.md").read_text(encoding="utf-8")
for tok in NUM.findall(fm): vals.add(tok.replace(",", ""))
out = []; bad = []
for nm in ("manuscript.docx", "build/supplementary.docx"):
    t = text(R / "submission/pmea" / nm); t = re.split(r"\nReferences", t)[0]   # reference list: verified registry metadata, not result numbers
    t = re.sub(r"\bsections?\s+\d+(\.\d+)?|^\s*\d\.\d+\b|\b[0-9a-f]*\d[0-9a-f]*[a-f][0-9a-f]*\b", " ", t, flags=re.M)  # section numbers, hex hashes
    t = re.sub(r"https?://\S+|doi\.org/\S+|\b[0-9a-f]{7,40}\b|\b\d{4}-\d{2}-\d{2}\b|\d{1,2}:\d{2}", " ", t)   # URLs, hashes, dates, times
    t = re.sub(r"\b(S|D|H|deviation|deviations|item|items|section|sections|Table|table|Figure|figure|version|TRM|S\d+)\s*\d+", " ", t)
    t = re.sub(r"\b\d+[a-g]\b", " ", t)  # TRIPOD item ids
    for tok in NUM.findall(t):
        k = tok.replace("−", "-").replace(",", "").lstrip("-")
        if k in vals or tok.replace("−", "-").replace(",", "") in vals or k in CONST: continue
        bad.append((nm, tok))
out.append(f"1. Number trace: {len(bad)} untraced numeric tokens")
for nm, tok in sorted(set(bad)): out.append(f"   UNTRACED {nm}: {tok}")
# 2. set sizes
T = pd.read_csv(R / "results/step7_pairs.csv"); D = pd.read_csv(R / "results/step7_dense.csv"); H = pd.read_csv(R / "results/phase3_h1.csv")
chk = {"H2 primary": (int(T.primary.sum()), int(N["n_primary"])), "dense": (int(D.dense.sum()), int(N["n_dense"])), "H1": (int(H.n.iloc[0]), int(N["h1_15_n"])),
       "S7": (int(T["S7 no AF / V-paced"].sum()), int(N["n_S7"])), "S3": (int(T["S3 Mac-Lab lead I"].sum()), int(N["n_S3"]))}
out.append("2. Set sizes (results file vs manuscript/figure 1 value): " + "; ".join(f"{k} {a}={b} {'OK' if a == b else 'MISMATCH'}" for k, (a, b) in chk.items()))
flow_sum = 24 - 2 == int(N["n_primary"]) and 72 - 10 == int(N["h1_15_n"]) and 20 - 1 == int(N["n_dense"])
out.append(f"   Flow arithmetic (24-2=H2, 72-10=H1, 20-1=dense): {'OK' if flow_sum else 'MISMATCH'}")
# 3. claim scan
ms = text(R / "submission/pmea/manuscript.docx")
BAN = ["encodes phenotype", "not hemodynamics", "cannot track", "does not track pcwp", "measures pcwp", "proves", "no tracking", "the ecg cannot", "ecg does not contain",
       "equivalence was shown", "prespecified equivalence margin", "independent replication of", "apple watch measures"]
hits = [(b, ms.lower()[max(0, ms.lower().find(b) - 70):ms.lower().find(b) + len(b)]) for b in BAN if b in ms.lower()]
out.append(f"3. Claim scan, phrases exceeding the narrow claim: {hits if hits else 'none found'}")
neg = [m for m in re.finditer(r"[^.]*\b(not|no)\b[^.]*\b(tracking|track)\b[^.]*\.", ms, re.I)]
out.append(f"   Sentences mentioning (not/no) + track(ing), for manual review: {len(neg)}")
for m in neg: out.append("   - " + " ".join(m.group(0).split())[:220])
(B / "consistency_check.txt").write_text("\n".join(out) + "\n", encoding="utf-8"); print("\n".join(out))
