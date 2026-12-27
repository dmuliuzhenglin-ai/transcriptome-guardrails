#!/usr/bin/env python3
from pathlib import Path
import pandas as pd

D = Path(r"D:\癫痫_复现审计\data\geo")
OLD = Path(r"C:\Users\19367\Desktop\小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究\2026-12-13_GigaScience_Revision\audit_rebuild")
for label, path, idx in [
    ("GSE32534_expr", D/"GSE32534_expr.csv", 0),
    ("GSE32534_meta", D/"GSE32534_meta.csv", None),
    ("GSE16969_expr", D/"GSE16969_expr.csv", 0),
    ("GSE16969_meta", D/"GSE16969_meta.csv", None),
    ("GSE143272_expr", D/"GSE143272_expr.csv", 0),
    ("GSE143272_meta", D/"GSE143272_meta.csv", None),
    ("overlap_long", OLD/"output"/"overlap_long.csv", None),
    ("pipeline_summary", OLD/"output"/"pipeline_summary.csv", None),
    ("mapping_table", OLD/"output"/"mapping_table.csv", None),
    ("pipeline_deg_long", OLD/"output"/"pipeline_deg_long.csv", None),
    ("P001", OLD/"output"/"pipeline_deg"/"P001.csv", None),
    ("list_yang", OLD/"output"/"list_yang2024.csv", None),
    ("list_sun", OLD/"output"/"list_sun2024.csv", None),
    ("list_zhang", OLD/"output"/"list_zhang2025.csv", None),
    ("map_GPL570", OLD/"output"/"map_GPL570.csv", None),
    ("map_GPL10558", OLD/"output"/"map_GPL10558.csv", None),
]:
    print("\n===", label, "===")
    if not path.exists():
        print("MISSING", path)
        continue
    try:
        df = pd.read_csv(path, nrows=5, index_col=idx if idx is not None else False)
        full_head = pd.read_csv(path, nrows=0)
        print("columns:", list(full_head.columns)[:30])
        print(df.iloc[:2, :min(6, df.shape[1])].to_string())
        # cheap row count
        with path.open("rb") as f:
            n = sum(1 for _ in f) - 1
        print("rows approx:", n)
    except Exception as e:
        print("ERROR", repr(e))
