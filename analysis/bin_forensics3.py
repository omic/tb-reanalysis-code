"""Is bin ORDERED by age? And is the modal structure 1 case : 2 controls
with extra controls appended? Test the ordering formally."""
import os as _os
_BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats

B = _BASE
ss=pd.read_csv(f"{B}/acs_recount/acs_samplesheet.tsv",sep="\t")
pm=pd.read_csv(f"{B}/acs_recount/acs_participant_map.tsv",sep="\t")
d=ss.merge(pm,on="run",how="inner"); d["y"]=d.group.str.contains("case").astype(int)
P=d.groupby("participant_id").agg(bin=("bin","first"),y=("y","max"),age=("age","first"),
    gender=("gender","first"),ethnicity=("ethnicity","first")).reset_index()

bm=P.groupby("bin").agg(age=("age","mean"),n=("y","size"),prog=("y","sum"),
                        sex=("gender",lambda s:s.mode().iat[0]))
print("=== is bin ORDERED by age? ===")
r,p=stats.spearmanr(bm.index.values, bm.age.values)
print(f"  Spearman(bin number, mean age) rho = {r:+.3f}  p = {p:.3g}")
print("\n  bin -> mean age, modal sex, n, prog")
for b,row in bm.iterrows():
    print(f"    {int(b):>2}: age {row.age:>5.2f}  {row.sex:<7} n={int(row.n):>2} prog={int(row.prog)}")

print("\n=== ethnicity: is it constant? ===")
print(f"  {P.ethnicity.value_counts().to_dict()}")

print("\n=== modal structure ===")
c=bm[bm.prog>0]
print(f"  bins with >=1 progressor: {len(c)}")
print(f"  of these, exactly 1 case + 2 controls: {((c.prog==1)&(c.n==3)).sum()}")
print(f"  controls per case, median = {((c.n-c.prog)/c.prog).median():.2f}")
print(f"\n  case-free bins (n participants): "
      f"{sorted(bm[bm.prog==0].n.astype(int).tolist())}")
print(f"  total participants in case-free bins: {int(bm[bm.prog==0].n.sum())} "
      f"of {int(bm.n.sum())} ({100*bm[bm.prog==0].n.sum()/bm.n.sum():.1f}%)")
