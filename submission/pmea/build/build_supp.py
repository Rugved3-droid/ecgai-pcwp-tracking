"""Build supplementary.docx from supp_src.md (same placeholder/citation rules as build_ms.py; fails on anything
unresolved; checks the IOP title <= 30 characters and description <= 30 words).
Usage: python -I submission/pmea/build/build_supp.py <project root>
"""
import json, re, sys
from pathlib import Path
from docx import Document
from docx.shared import Pt, Cm
from docx.oxml.ns import qn
from docx.enum.section import WD_ORIENT

sys.stdout.reconfigure(encoding="utf-8")
R = Path(sys.argv[1]); B = R / "submission/pmea/build"; OUT = R / "submission/pmea"
src_ms = (B / "build_ms.py").read_text(encoding="utf-8")
ns = {}; exec(compile(src_ms[src_ms.index("MANUAL = {"):src_ms.index("TITLE =")], "build_ms:manual", "exec"), ns)
exec(compile(src_ms[src_ms.index("def initials"):src_ms.index("SRC = (B")], "build_ms:refs", "exec"),
     dict(ns, re=re, META=json.load(open(B / "refs/meta_doi.json", encoding="utf-8")), MANUAL=ns["MANUAL"]) | {"REF": None}) if False else None
META = json.load(open(B / "refs/meta_doi.json", encoding="utf-8")); MANUAL = ns["MANUAL"]
g = dict(re=re, META=META, MANUAL=MANUAL); exec(compile(src_ms[src_ms.index("def initials"):src_ms.index("SRC = (B")], "build_ms:refs", "exec"), g); REF = g["REF"]
N = json.load(open(B / "numbers.json", encoding="utf-8"))
SRC = (B / "supp_src.md").read_text(encoding="utf-8")
miss = sorted(set(re.findall(r"\{([A-Za-z0-9_]+)\}", SRC)) - set(N)); assert not miss, f"unresolved placeholders: {miss}"
SRC = re.sub(r"\{([A-Za-z0-9_]+)\}", lambda m: str(N[m[1]]), SRC)
used = []
def cites(m):
    keys = [k.strip().lstrip("@") for k in m[1].split(";")]
    for k in keys:
        assert k in REF, k
        if k not in used: used.append(k)
    return "(" + ", ".join(REF[k]["cite"] for k in keys) + ")"
SRC = re.sub(r"\[(@[^\]]+)\]", cites, SRC)
title = re.search(r"\*\*Title:\*\* (.+)", SRC)[1].strip(); desc = re.search(r"\*\*Description:\*\* (.+)", SRC)[1].strip()
assert len(title) <= 30, title; assert len(desc.split()) <= 30, len(desc.split())

doc = Document(); st = doc.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(10.5); st.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
st.paragraph_format.space_after = Pt(4)
sec = doc.sections[0]; sec.orientation = WD_ORIENT.LANDSCAPE; sec.page_width, sec.page_height = sec.page_height, sec.page_width
for s in doc.sections: s.left_margin = s.right_margin = s.top_margin = s.bottom_margin = Cm(2)
def runs(p, text, size=None):
    for part in re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)", text):
        if not part: continue
        if part.startswith("**"): r = p.add_run(part[2:-2]); r.bold = True
        elif part.startswith("*"): r = p.add_run(part[1:-1]); r.italic = True
        elif part.startswith("`"): r = p.add_run(part[1:-1]); r.font.name = "Courier New"
        else: r = p.add_run(part)
        if size: r.font.size = Pt(size)
def heading(t, lvl):
    p = doc.add_paragraph(); r = p.add_run(t); r.bold = True; r.font.size = Pt(14 if lvl == 1 else 12); p.paragraph_format.space_before = Pt(10); p.paragraph_format.keep_with_next = True
def table(rows):
    t = doc.add_table(rows=len(rows), cols=len(rows[0])); t.style = "Table Grid"
    for i, row in enumerate(rows):
        for j, v in enumerate(row):
            c = t.cell(i, j); c.text = ""; p = c.paragraphs[0]; p.paragraph_format.space_after = Pt(0); runs(p, v, size=8.5)
            if i == 0:
                for r in p.runs: r.bold = True
    doc.add_paragraph()
lines = SRC.split("\n"); i = 0; para = []
def flush():
    global para
    if para: runs(doc.add_paragraph(), " ".join(para)); para = []
while i < len(lines):
    L = lines[i]
    if L.startswith("# "): flush(); heading(L[2:], 1)
    elif L.startswith("## "): flush(); heading(L[3:], 2)
    elif L.startswith("|"):
        flush(); rows = []
        while i < len(lines) and lines[i].startswith("|"):
            if not re.fullmatch(r"\|[\s\-|]+\|", lines[i]): rows.append([c.strip() for c in lines[i].strip("|").split("|")])
            i += 1
        table(rows); continue
    elif re.match(r"\d+\. ", L): flush(); runs(doc.add_paragraph(style="List Number"), L.split(". ", 1)[1])
    elif L.startswith("- "): flush(); runs(doc.add_paragraph(style="List Bullet"), L[2:])
    elif not L.strip(): flush()
    else: para.append(L.strip())
    i += 1
flush()
heading("References (supplement)", 1)
for k in sorted(used, key=lambda k: REF[k]["sort"].lower()):
    p = doc.add_paragraph(); p.paragraph_format.left_indent = Cm(0.8); p.paragraph_format.first_line_indent = Cm(-0.8); runs(p, REF[k]["text"], size=9.5)
doc.save(OUT / "build/supplementary.docx"); print(f"supplementary.docx: title '{title}' ({len(title)} chars), description {len(desc.split())} words, {len(used)} references")
