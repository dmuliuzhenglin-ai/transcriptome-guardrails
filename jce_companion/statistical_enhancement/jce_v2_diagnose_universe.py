from pathlib import Path
import pandas as pd, numpy as np
GEO=Path(r"D:\癫痫_复现审计\data\geo")
OLD=Path(r"C:\Users\19367\Desktop\小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究\2026-12-13_GigaScience_Revision\audit_rebuild")
files={"GSE32534":("GSE32534_expr.csv","Unnamed: 0","GPL570","PROBEID","SYMBOL"),
"GSE16969":("GSE16969_expr.csv","probe","GPL570","PROBEID","SYMBOL"),
"GSE143272":("GSE143272_expr.csv","probe","GPL10558","ID","SYMBOL")}
for ds,(f,ic,pl,pc,sc) in files.items():
    e=pd.read_csv(GEO/f,nrows=5)
    full=sum(1 for _ in open(GEO/f,encoding="utf-8",errors="replace"))-1
    m=pd.read_csv(OLD/"output"/f"map_{pl}.csv")
    idx=pd.read_csv(GEO/f,usecols=[0])
    ids=idx.iloc[:,0].astype(str)
    mp=dict(zip(m[pc].astype(str),m[sc].astype(str).str.upper()))
    mapped=ids.map(mp)
    print(f"\n{ds}: expr_rows={full}, first_ids={ids.head(3).tolist()}")
    print(f"  map_rows={len(m)}, map_unique_symbols={m[sc].nunique()}, id_match={mapped.notna().mean():.3f}, mapped_unique_symbols={mapped.dropna().nunique()}")

ov=pd.read_csv(OLD/"output"/"overlap_long.csv")
dl=pd.read_csv(OLD/"output"/"pipeline_deg_long.csv")
lists={"yang2024":"list_yang2024.csv","sun2024":"list_sun2024.csv","zhang2025":"list_zhang2025.csv"}
deg={p:set(g.symbol.astype(str).str.upper()) for p,g in dl.groupby("pipeline_id")}
maps={}
for pl,pc,sc in [("GPL570","PROBEID","SYMBOL"),("GPL10558","ID","SYMBOL")]:
    m=pd.read_csv(OLD/"output"/f"map_{pl}.csv"); maps[pl]=set(m[sc].astype(str).str.upper())
exprU={}
for ds,(f,ic,pl,pc,sc) in files.items():
    e=pd.read_csv(GEO/f,index_col=0); mp=dict(zip(pd.read_csv(OLD/"output"/f"map_{pl}.csv")[pc].astype(str),pd.read_csv(OLD/"output"/f"map_{pl}.csv")[sc].astype(str).str.upper()))
    s=pd.Series(e.index.astype(str).map(mp)).dropna(); exprU[ds]=set(s)
rows=[]
for _,r in ov[ov.same_dataset].iterrows():
    if not ((r.contrast=="C3" and r.published_list=="yang2024") or (r.contrast=="C2" and r.published_list=="sun2024")): continue
    Umap=maps["GPL10558" if r.dataset=="GSE143272" else "GPL570"]; Uexpr=exprU[r.dataset]
    B=set(pd.read_csv(OLD/"output"/lists[r.published_list]).symbol.astype(str).str.upper())
    A=deg.get(r.pipeline_id,set())
    rows.append(dict(pid=r.pipeline_id,ds=r.dataset,eng=r.engine,rule=r.rule,fc=r.fc,
        obs=r.overlap_n,n_deg_col=r.n_deg,K_long=len(A),K_map=len(A&Umap),K_expr=len(A&Uexpr),
        N_map=len(B&Umap),N_expr=len(B&Uexpr),M_map=len(Umap),M_expr=len(Uexpr),
        exp_map=r.n_deg*len(B&Umap)/len(Umap),exp_expr=len(A&Uexpr)*len(B&Uexpr)/len(Uexpr)))
x=pd.DataFrame(rows)
print("\nL1 n=",len(x))
print(x.groupby("ds").agg(n=("pid","size"),M_map=("M_map","median"),M_expr=("M_expr","median"),
  K_col_med=("n_deg_col","median"),K_long_med=("K_long","median"),K_expr_med=("K_expr","median"),
  N_map=("N_map","median"),N_expr=("N_expr","median"),obs=("obs","median"),
  exp_map=("exp_map","median"),exp_expr=("exp_expr","median")).to_string())
print("\nK mismatch rows:",(x.n_deg_col!=x.K_long).sum(),"Kexpr<Klong:",(x.K_expr<x.K_long).sum(),"Nexpr<Nmap:",(x.N_expr<x.N_map).sum())
print(x.head(12).to_string(index=False))
