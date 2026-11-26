import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
exec(open(f"{BASE}/gt_cluster.py").read().split("# cluster bootstrap")[0])
import numpy as np, pandas as pd
print("\n=== Model 2 coefficients, cluster-robust (per 10 percentage points for cell types) ===")
rows=[]
for nm in M2.columns:
    if nm=="const": continue
    b=f2c.params[nm]; se=f2c.bse[nm]; p=f2c.pvalues[nm]
    scale = 1.0 if nm=="acs_z" else 0.10   # cell types are proportions -> per 10pp
    rows.append((nm, b*scale, (b-1.96*se)*scale, (b+1.96*se)*scale, p))
df=pd.DataFrame(rows, columns=["term","beta","lo","hi","p"])
pd.set_option("display.width",200)
print(df.to_string(index=False, float_format=lambda v:f"{v:8.3f}"))

print("\n=== ACS alone, cluster-robust ===")
f1c=sm.Logit(y,M1).fit(cov_type="cluster",cov_kwds={"groups":g},disp=0)
print(f"ACS beta={f1c.params['acs_z']:.3f} SE={f1c.bse['acs_z']:.3f} "
      f"CI=[{f1c.params['acs_z']-1.96*f1c.bse['acs_z']:.3f}, {f1c.params['acs_z']+1.96*f1c.bse['acs_z']:.3f}] "
      f"OR={np.exp(f1c.params['acs_z']):.2f}")

print("\n=== sample/participant accounting ===")
import collections
pp=meta.groupby('participant_id')['y'].agg(['max','size'])
print(f"participants={len(pp)}  case-participants={(pp['max']==1).sum()}  control-participants={(pp['max']==0).sum()}")
print(f"samples per participant: median={pp['size'].median():.0f} range={pp['size'].min()}-{pp['size'].max()}")
cs=pp[pp['max']==1]['size']; ct=pp[pp['max']==0]['size']
print(f"  cases:    {cs.sum()} samples / {len(cs)} participants = {cs.mean():.2f}")
print(f"  controls: {ct.sum()} samples / {len(ct)} participants = {ct.mean():.2f}")
