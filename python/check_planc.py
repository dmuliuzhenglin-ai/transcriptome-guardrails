# -*- coding: utf-8 -*-
"""Plan C manuscript content self-check."""
import re
from docx import Document
from docx.shared import RGBColor

path = r"C:\Users\19367\Desktop\小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究\2026-12-12_PlanC_Guardrails_First\01_Manuscript\PlanC_Guardrails_Manuscript.docx"
doc = Document(path)

paras = [p.text for p in doc.paragraphs]
full = "\n".join(paras)

# 1. word count for main text (Abstract .. before Declarations), exclude refs/legends/figures
stop_markers = ("Declarations", "Figure legends", "Figures", "References")
main_words = 0
started = False
for p in doc.paragraphs:
    txt = p.text.strip()
    if txt == "Abstract":
        started = True
    if started and any(txt == m for m in stop_markers):
        break
    if started and txt:
        main_words += len(txt.split())
print("main-text words (Abstract->Conclusions):", main_words)

# 2. citation numbers used in body (before References section)
ref_idx = next(i for i, t in enumerate(paras) if t.strip() == "References")
body_text = "\n".join(paras[:ref_idx])
used = set()
for grp in re.findall(r"\[([0-9,]+)\]", body_text):
    for n in grp.split(","):
        used.add(int(n))
used = sorted(used)
print("distinct citation numbers used:", len(used))
missing = [n for n in range(1, 63) if n not in used]
print("reference numbers never cited:", missing)
print("out-of-range numbers:", [n for n in used if n > 62])

# 3. forbidden tokens
for bad in ["placeholder", "Placeholder", "PLACEHOLDER", "TODO", "严谨", "Kimi", "AUDIT-", "xxx"]:
    if bad in full:
        print("FOUND forbidden token:", bad)
print("forbidden-token scan done")

# 4. non-black runs / suspicious font colors
suspicious = 0
for p in doc.paragraphs:
    for r in p.runs:
        c = r.font.color
        if c is not None and c.rgb is not None and c.rgb != RGBColor(0, 0, 0):
            suspicious += 1
print("non-black runs:", suspicious)

# 5. embedded images count
imgs = len(doc.inline_shapes)
print("inline images:", imgs)
