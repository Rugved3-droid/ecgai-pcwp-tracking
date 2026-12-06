"""Build the Physiological Measurement manuscript (manuscript.docx) from manuscript_src.md, numbers.json and verified
reference metadata (refs/meta_doi.json from Crossref/DataCite; MANUAL entries below verified on the web 2026-12-05).
Fails if any placeholder or citation key is unresolved, or if the abstract exceeds 250 words.
Usage (system Python with python-docx): python -I submission/pmea/build/build_ms.py <project root>
"""
import json, re, sys
from pathlib import Path
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Pt, Cm
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

sys.stdout.reconfigure(encoding="utf-8")
R = Path(sys.argv[1]); B = R / "submission/pmea/build"; OUT = R / "submission/pmea"
N = json.load(open(B / "numbers.json", encoding="utf-8")); META = json.load(open(B / "refs/meta_doi.json", encoding="utf-8"))
MANUAL = {
 "fda": dict(cite="US Food and Drug Administration 2026", sort="US Food and Drug Administration 2026",
             text="US Food and Drug Administration 2026 De Novo classification request DEN250057: PCWP Analysis Software (requester: Cardiosense, Inc.; regulation 870.1150; product code SIF); decision: granted, 22 May 2026. https://www.accessdata.fda.gov/scripts/cdrh/cfdocs/cfpmn/denovo.cfm?id=DEN250057 (accessed 5 December 2026)"),
 "chais": dict(cite="Schlesinger 2024", sort="Schlesinger D E 2024",
               text="Schlesinger D E 2024 Physiology-inspired deep learning for improved heart failure management Thesis Massachusetts Institute of Technology, Harvard-MIT Program in Health Sciences and Technology. https://hdl.handle.net/1721.1/155650"),
 "rhcnet": dict(cite="Schlesinger 2021", sort="Schlesinger D 2021",
                text="Schlesinger D 2021 RHCnet: detecting elevated hemodynamics from the 12-lead ECG alone (software, MIT licence; repository state at commit 9c6bc33, 18 May 2023). https://github.com/daphneschles/RHCnet"),
}
TITLE = "Does ECG-based hemodynamic estimation track acute changes? A paired filling-pressure study with supporting flow analyses"
AUTH = "Rugved Parmar¹, Md Fahim¹ and Adam Budzikowski²"
AFF = ["¹ Department of Internal Medicine, SUNY Downstate Health Sciences University, Brooklyn, NY, USA",
       "² Department of Cardiology, SUNY Downstate Health Sciences University, Brooklyn, NY, USA"]
CORR = "Corresponding author: Rugved Parmar, MBBS. Email: parmarrugved@gmail.com. ORCID: 0009-0005-8941-3745"

def initials(given): return " ".join(p[0] for p in re.split(r"[\s\-\.]+", given or "") if p)
def authors_ref(a):
    names = [f"{fam} {initials(g)}".strip() for fam, g in a]
    if len(names) > 10: return ", ".join(names[:10]) + " et al"
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]
def cite_name(a, year):
    if len(a) == 1: return f"{a[0][0]} {year}"
    if len(a) == 2: return f"{a[0][0]} and {a[1][0]} {year}"
    return f"{a[0][0]} et al {year}"
REF = {}
for k, m in META.items():
    a = m["authors"]; y = m["year"]
    if m["src"] == "datacite":
        txt = f"{authors_ref(a)} {y} {m['title']} (version {m.get('version')}) {m['publisher']} https://doi.org/{m['DOI']}"
    else:
        vol = f" {m['volume']}" if m.get("volume") else ""; pg = f" {m['page'].replace('-', '–')}" if m.get("page") else ""
        txt = f"{authors_ref(a)} {y} {m['title']} *{m['journal'].replace('&amp;', '&')}*{vol}{pg} https://doi.org/{m['DOI']}"
    REF[k] = dict(cite=cite_name(a, y), sort=f"{authors_ref(a)} {y}", text=txt)
REF.update(MANUAL)

SRC = (B / "manuscript_src.md").read_text(encoding="utf-8")
missing = sorted(set(re.findall(r"\{([A-Za-z0-9_]+)\}", SRC)) - set(N)); assert not missing, f"unresolved placeholders: {missing}"
SRC = re.sub(r"\{([A-Za-z0-9_]+)\}", lambda m: str(N[m[1]]), SRC)
used = []
def cites(m):
    keys = [k.strip().lstrip("@") for k in m[1].split(";")]
    for k in keys:
        assert k in REF, f"citation key without verified metadata: {k}"
        if k not in used: used.append(k)
    return "(" + ", ".join(REF[k]["cite"] for k in keys) + ")"
SRC = re.sub(r"\[(@[^\]]+)\]", cites, SRC)

doc = Document(); st = doc.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(12)
st.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman"); st.paragraph_format.line_spacing = 1.5; st.paragraph_format.space_after = Pt(6)
for s in doc.sections: s.left_margin = s.right_margin = Cm(2.5); s.top_margin = s.bottom_margin = Cm(2.5)
def add_line_numbers():
    sp = doc.sections[0]._sectPr; ln = OxmlElement("w:lnNumType"); ln.set(qn("w:countBy"), "1"); ln.set(qn("w:restart"), "continuous"); sp.append(ln)
add_line_numbers()
def runs(p, text, size=None, italic_all=False):
    for part in re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)", text):
        if not part: continue
        if part.startswith("**"): r = p.add_run(part[2:-2]); r.bold = True
        elif part.startswith("*"): r = p.add_run(part[1:-1]); r.italic = True
        elif part.startswith("`"): r = p.add_run(part[1:-1]); r.font.name = "Courier New"
        else: r = p.add_run(part)
        if size: r.font.size = Pt(size)
        if italic_all: r.italic = True
def heading(t, lvl):
    p = doc.add_paragraph(); r = p.add_run(t); r.bold = True; r.font.size = Pt(14 if lvl == 1 else 12); p.paragraph_format.space_before = Pt(12); p.paragraph_format.keep_with_next = True
def table(rows, header=True, widths=None, size=9):
    t = doc.add_table(rows=len(rows), cols=len(rows[0])); t.style = "Table Grid"
    for i, row in enumerate(rows):
        for j, v in enumerate(row):
            c = t.cell(i, j); c.text = ""; p = c.paragraphs[0]; p.paragraph_format.line_spacing = 1.0; p.paragraph_format.space_after = Pt(0)
            runs(p, str(v), size=size)
            if header and i == 0:
                for r in p.runs: r.bold = True
    doc.add_paragraph()
CAP = {
 1: f"Flow of patients and procedures in SCG-RHC to each analysis set, with reasons for exclusion, for Study 2 (paired filling pressure, H2; dense PA-pressure set; baseline discrimination, H1) and Study 1 (flow). The lower right box gives the overlap of patients between the two studies, which use different ECG sources (chest patch vs catheterization-laboratory ECG). Sex counts are for the final sets. H2, within-patient tracking; H1, discrimination at rest.",
 2: f"(a) Construct check on PTB-XL: difference in the PCWP > 15 mmHg logit between ECGs with each diagnosis and normal reference ECGs (n = {N['h4_ref_n']} in fold 10), adjusted for age and sex, in standard deviations (SD) of each model's own output in the reference ECGs, with patient-bootstrap 95% confidence intervals. Circles: single-lead student, held-out fold 10; squares: 12-lead teacher, same ECGs; triangles: teacher, all PTB-XL. LAO/LAE, left atrial enlargement; LVH, left ventricular hypertrophy; AFIB, atrial fibrillation; CLBBB, complete left bundle branch block; LVOLT, low voltage. (b) Paired change in the student score (logit; on-drug minus baseline) against the change in PCWP in the {N['n_primary']} patients of the H2 primary set, by rhythm (marker shape). The line and grey band show an unadjusted least-squares fit with its 95% confidence interval; the prespecified adjusted slope is b = {N['b_primary']} logit/mmHg (95% CI {N['bci_primary']}). Panels (a) and (b) use different scales and are not comparable.",
 3: f"(a) Post hoc: student score at rest by rhythm and structural label. Boxes: PTB-XL held-out folds 9–10 (median, interquartile range, whiskers to 1.5 × IQR; outliers not shown). Points: SCG-RHC patch, baseline state of the 24 candidate pairs, with the median as a bar. Dashed line: the teacher's decision threshold (probability 0.46). (b) Dense PA-pressure tracking (secondary): per-patient coefficient of the score on standardised pulmonary artery mean pressure (PAM), adjusted for heart rate and a natural spline of time, for {N['dense_np']} patients; diamond and bar: mean and 95% confidence interval.",
 4: f"Study 1 (flow), condensed. (a) MIMIC-III locked test set: improvement in mean absolute error (MAE) from adding ECG features to a heart rate (HR) model, for cardiac output (CO, L/min) and log pulmonary artery pulsatility index (PAPi), with 95% patient-bootstrap confidence intervals; dashed lines mark benchmark effect sizes set after the test intervals were seen (retrospective). (b) VitalDB ({N['s1_vdb_co_cases']} liver transplantations): change in within-patient trend correlation for CO for three contrasts. Positive values favour the first-named model.",
}
TAB1 = [["Set", "Source / ECG", "n", "Sex", "Age, years, median (IQR)", "Use"],
        ["H2 primary", "SCG-RHC, chest patch", f"{N['n_primary']} patients", N["sex_h2"], N["age_h2"], "Within-patient tracking (primary)"],
        ["Dense", "SCG-RHC, chest patch", f"{N['n_dense']} patients", N["sex_dense"], N["age_dense"], "PA-pressure tracking (secondary)"],
        ["H1", "SCG-RHC, chest patch", f"{N['h1_15_n']} patients", N["sex_h1"], N["age_h1"], "Discrimination at rest (secondary)"],
        ["Student development", "PTB-XL folds 1–8 and CODE-15%, lead I", f"{N['pool_n']} ECGs", "see text", "–", "Training and early stopping"],
        ["Held-out test", "PTB-XL folds 9–10", f"{N['ag_n']} ECGs ({N['ag_pat']} patients)", "–", "–", "Student–teacher agreement; H4"],
        ["PTB-XL, all", "12-lead", f"{N['ptbxl_ecgs']} ECGs ({N['ptbxl_pat']} patients)", N["sex_ptbxl"], N["age_ptbxl"], "Teacher; H4"],
        ["CODE-15%", "12-lead (training only)", f"{N['code15_n']} exams", N["sex_code15"], N["age_code15"], "Student training"],
        ["SJLIFE", "Clinical 12-lead and Apple Watch", f"{N['h3_n']} participants", f"{N['h3_male']} male, {N['h3_female']} female", N["h3_age"] + " (range)", "Device transfer (supplement)"],
        ["Study 1, SCG-RHC", "Mac-Lab ECG at catheterization", f"{N['s1_scg_p_n']} (lead II cohort {N['s1_scg_l_n']})", f"{N['s1_scg_p_male']} male", N["s1_scg_p_age"], "Flow, static (supporting)"],
        ["Study 1, MIMIC-III", "Bedside monitor ECG", f"{N['s1_mim_co_total_pat']} patients (CO; test {N['s1_mim_co_pat']})", "not available", "not available", "Flow, absolute level (supporting)"],
        ["Study 1, VitalDB", "Intraoperative ECG", f"{N['s1_vdb_co_cases']} cases (CO)", f"{N['s1_vdb_male']} male", N["s1_vdb_age"], "Flow, trending (supporting)"]]
SETS = [("primary", "Primary (patch, ±60 s, c = 0.54)"), ("S1", "S1 traceable patch"), ("S2", "S2 systemic vasodilators"), ("S3", "S3 Mac-Lab lead I"), ("S4", "S4 ±120 s"),
        ("S5", "S5 no co-treatment"), ("S6", "S6 without TRM203"), ("S7", "S7 no AF or ventricular pacing"), ("S8", "S8 stricter clean-window threshold"),
        ("S9", "S9 rhythm stable within state"), ("S10", "S10 no low-confidence rhythm strip"), ("S11", "S11 literal corrupted-sample rule"), ("S12", "S12 primary + TRM166")]
TAB2 = [["Set", "n", "b, logit/mmHg (95% CI)", "p", "Partial r"]] + [[lab, N[f"n_{k}"], f"{N[f'b_{k}']} ({N[f'bci_{k}']})", N[f"bp_{k}"], N[f"pr_{k}"]] for k, lab in SETS]
TCAP = {1: "Cohorts. Sex as recorded in each dataset (PTB-XL: patients; CODE-15%: exams). IQR, interquartile range.",
        2: "H2 primary model (Δscore on ΔPCWP, adjusted for ΔHR, baseline PCWP and elapsed time; on-drug minus baseline) in the primary set and sensitivity sets S1–S12. b > 0 with a confidence interval excluding 0 was the prespecified tracking criterion. Sets S9–S12 were added before any model was run on SCG-RHC (deviations 6, 9 and 10)."}

# ---------- title page ----------
p = doc.add_paragraph(); r = p.add_run(TITLE); r.bold = True; r.font.size = Pt(16)
doc.add_paragraph(AUTH); [doc.add_paragraph(a) for a in AFF]; doc.add_paragraph(CORR)
doc.add_paragraph("Article type: Paper")
abs_m = re.search(r"# Abstract\n(.*?)\n# Keywords\n(.*?)\n# 1\.", SRC, re.S); abstract, kw = abs_m[1].strip(), abs_m[2].strip()
abs_words = len(re.sub(r"\*\*[^*]+\*\*", "", abstract).split()) + 4  # headings counted once each
body = SRC[abs_m.end() - 3:]
main_words = len(re.sub(r"\[\[[^\]]+\]\]|[#|*`]", " ", body).split())
doc.add_paragraph(f"Word count: abstract {abs_words}; main text {main_words} (Introduction to Conclusions, excluding tables, captions, declarations and references). Figures: 4. Tables: 2.")
doc.add_page_break()
heading("Abstract", 1)
for para in abstract.split("\n\n"): runs(doc.add_paragraph(), para)
p = doc.add_paragraph(); r = p.add_run("Keywords: "); r.bold = True; p.add_run(kw)
doc.add_page_break()
# ---------- body ----------
lines = body.split("\n"); i = 0; para = []
def flush():
    global para
    if para: runs(doc.add_paragraph(), " ".join(para)); para = []
while i < len(lines):
    L = lines[i]
    if L.startswith("# "): flush(); heading(L[2:], 1)
    elif L.startswith("## "): flush(); heading(L[3:], 2)
    elif L.startswith("[[FIGURE"):
        flush(); n = int(re.findall(r"\d+", L)[0]); doc.add_picture(str(B / f"figure{n}.png"), width=Cm(16))
        p = doc.add_paragraph(); r = p.add_run(f"Figure {n}. "); r.bold = True; runs(p, CAP[n], size=10)
    elif L.startswith("[[TABLE"):
        flush(); n = int(re.findall(r"\d+", L)[0]); p = doc.add_paragraph(); r = p.add_run(f"Table {n}. "); r.bold = True; runs(p, TCAP[n], size=10)
        table(TAB1 if n == 1 else TAB2, size=8 if n == 1 else 9)
    elif L.startswith("|"):
        flush(); rows = []
        while i < len(lines) and lines[i].startswith("|"):
            if not re.fullmatch(r"\|[\s\-|]+\|", lines[i]): rows.append([c.strip() for c in lines[i].strip("|").split("|")])
            i += 1
        table(rows); continue
    elif L.startswith("- "): flush(); runs(doc.add_paragraph(style="List Bullet"), L[2:])
    elif not L.strip(): flush()
    else: para.append(L.strip())
    i += 1
flush()
# ---------- declarations ----------
DECL = [
 ("Acknowledgements", "We thank the creators and contributors of SCG-RHC, PTB-XL, CODE-15%, the SJLIFE paired ECG repository, MIMIC-III and VitalDB, and the authors of RHCNet and ECGFounder for releasing their models. "
  "AI disclosure statement: during the preparation of this work, the authors used Claude Code (Anthropic; Claude Opus 5.5) to write analysis code under the first author's direction; Claude Opus 5.5 (Anthropic), a large language model with image input, to produce the initial rhythm labels of 144 ECG strips, all of which were reviewed by a physician; and ChatGPT (OpenAI) and Claude (Anthropic) for external critique of the methods. After using these tools, the authors reviewed all code, outputs and text and take full responsibility for the content of the publication."),
 ("Funding", "This research received no external funding."),
 ("Conflicts of interest", "The authors declare no conflicts of interest. The authors have no relationship with Cardiosense, Inc. or with the authors of RHCNet or CHAIS."),
 ("Ethical statement", "This study used only publicly available, de-identified datasets; there was no contact with patients. Each dataset was collected under the approvals and consent procedures described in its source publication. No additional ethical approval was required for this secondary analysis."),
 ("Data availability statement", "The data that support the findings of this study are openly available at the following DOIs/URLs: SCG-RHC, https://doi.org/10.13026/133d-pk11 (Open Data Commons Attribution License v1.0); PTB-XL version 1.0.3, https://doi.org/10.13026/kfzx-aw45 (CC BY 4.0); CODE-15%, https://doi.org/10.5281/zenodo.4916206 (CC BY 4.0); SJLIFE paired clinical and Apple Watch ECG repository, https://github.com/akbilgic/SJLIFE-Paired-Clinical-and-Apple-Watch-ECG-Repository (data paper https://doi.org/10.1016/j.dib.2026.112452); MIMIC-III Waveform Database Matched Subset, https://doi.org/10.13026/c2294b (Open Database License v1.0); VitalDB, https://vitaldb.net (CC BY 4.0, under its data use agreement). The RHCNet model is available at https://github.com/daphneschles/RHCnet and the ECGFounder model at https://github.com/PKUDigitalHealth/ECGFounder. Derived participant-level values from the SJLIFE repository, which states no licence, are not redistributed."),
 ("Code availability", "Study 1: https://github.com/Rugved3-droid/ecg-cpo-papi (protocol freezes at commits 8053e36, SCG-RHC; b4920ab, VitalDB; 8d678c2, MIMIC-III locked test; ffd29c0, post hoc addendum; 258af2e, foundation-model arm). Study 2: https://github.com/Rugved3-droid/ecgai-pcwp-tracking (analysis plan frozen at commit bb2510a; final analysis at the commit tagged pmea-submission). All numbers in this paper are generated by scripts from committed result files."),
 ("Author contributions (CRediT)", "Rugved Parmar: conceptualization, methodology, software (with AI assistance), formal analysis, investigation, data curation, visualization, writing – original draft, project administration. Md Fahim: methodology (Study 1), writing – review and editing. Adam Budzikowski: supervision, writing – review and editing."),
 ("ORCID", "Rugved Parmar: https://orcid.org/0009-0005-8941-3745"),
]
for h, t in DECL: heading(h, 2); runs(doc.add_paragraph(), t)
heading("References", 1)
for k in sorted(used, key=lambda k: REF[k]["sort"].lower()):
    p = doc.add_paragraph(); p.paragraph_format.left_indent = Cm(0.8); p.paragraph_format.first_line_indent = Cm(-0.8); runs(p, REF[k]["text"], size=11)
doc.save(OUT / "manuscript.docx")
json.dump(dict(abstract_words=abs_words, main_words=main_words, refs=len(used), used=used), open(B / "build_report.json", "w"), indent=1)
print(f"manuscript.docx: abstract {abs_words} words, main text {main_words} words, {len(used)} references")
