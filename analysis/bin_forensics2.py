"""32 bins vs 17 demographic cells -> bin is NOT just (age,gender,ethnicity).
What else distinguishes bins sharing a demographic cell? Test the other
deposited variables, and the participant-code site prefix."""
import os as _os
_BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np, pandas as pd

B = _BASE
ss=pd.read_csv(f"{B}/acs_recount/acs_samplesheet.tsv",sep="\t")
pm=pd.read_csv(f"{B}/acs_recount/acs_participant_map.tsv",sep="\t")
d=ss.merge(pm,on="run",how="inner"); d["y"]=d.group.str.contains("case").astype(int)
print("samplesheet columns:", list(d.columns))

P=d.groupby("participant_id").agg(
    bin=("bin","first"), y=("y","max"), age=("age","first"),
    gender=("gender","first"), ethnicity=("ethnicity","first"),
    qft=("qft",lambda s: s.dropna().iloc[0] if s.notna().any() else None),
    tst=("tst",lambda s: s.dropna().iloc[0] if s.notna().any() else None),
    prevtb=("prev_tb","first") if "prev_tb" in d.columns else ("age","size"),
).reset_index()

P["demo"]=P.age.astype(str)+"|"+P.gender.astype(str)+"|"+P.ethnicity.astype(str)

print("\n=== demographic cells split across MULTIPLE bins ===")
for demo,grp in P.groupby("demo"):
    bins=sorted(grp["bin"].unique())
    if len(bins)>1:
        rows=[]
        for b in bins:
            sub=grp[grp["bin"]==b]
            rows.append(f"bin{b}(n={len(sub)},prog={int(sub.y.sum())})")
        print(f"  {demo:<24} -> {len(bins)} bins: {' '.join(rows)}")

# site prefix from participant code
P["site"]=P.participant_id.astype(str).str.extract(r'(\d{2})')[0]
print("\n=== does bin align with the site prefix in the participant code? ===")
ct=pd.crosstab(P["bin"],P["site"])
pure=(ct>0).sum(axis=1)
print(f"  bins drawing from exactly ONE site prefix: {(pure==1).sum()}/{len(pure)}")
print(f"  distinct site prefixes: {sorted(P.site.dropna().unique())}")

print("\n=== bin size vs progressor count: is it a 1:2 design anywhere? ===")
comp=P.groupby("bin").agg(n=("y","size"),prog=("y","sum"))
comp["ratio"]=(comp.n-comp.prog)/comp.prog.replace(0,np.nan)
print(f"  bins with EXACTLY 1 progressor and 2 controls (true 1:2): "
      f"{((comp.prog==1)&(comp.n==3)).sum()}")
print(f"  control:case ratio among bins with >=1 progressor: "
      f"median={comp.ratio.median():.2f} range=[{comp.ratio.min():.2f},{comp.ratio.max():.2f}]")
