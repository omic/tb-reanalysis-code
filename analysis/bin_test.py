"""Point 3: test the matched-set hypothesis against the DOCUMENTED matching
variables (Penn-Nicholson 2020: age, gender, ethnicity, school, prior TB).

If bin is a matched-set identifier, participants sharing a bin should be MORE
homogeneous on the matching variables than random participant groups of the
same sizes. That is a testable prediction, not an inference from shape alone."""
import numpy as np, pandas as pd

import os as _os
B = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
ss = pd.read_csv(f"{B}/acs_recount/acs_samplesheet.tsv", sep="\t")
pm = pd.read_csv(f"{B}/acs_recount/acs_participant_map.tsv", sep="\t")
d = ss.merge(pm, on="run", how="inner")
d["y"] = d.group.str.contains("case").astype(int)

# one row per participant
P = d.groupby("participant_id").agg(
    bin=("bin","first"), y=("y","max"), age=("age","first"),
    gender=("gender","first"), ethnicity=("ethnicity","first")).reset_index()
print(f"participants: {len(P)}; bins: {P['bin'].nunique()}")
print(f"available documented matching vars here: age, gender, ethnicity")
print("(school of attendance and prior TB history are not in the deposit)\n")

def homogeneity(labels):
    """mean within-group agreement for categorical vars; mean within-group SD for age."""
    out = {}
    for v in ["gender","ethnicity"]:
        agree=[]
        for b, grp in P.groupby(labels):
            if len(grp)<2: continue
            vc = grp[v].value_counts()
            agree.append(vc.iloc[0]/len(grp))     # modal fraction
        out[v]=np.mean(agree)
    sds=[]
    for b, grp in P.groupby(labels):
        if len(grp)<2: continue
        sds.append(grp["age"].std(ddof=0))
    out["age_sd"]=np.nanmean(sds)
    return out

obs = homogeneity(P["bin"].values)
print(f"OBSERVED within-bin homogeneity:")
print(f"  gender    modal fraction : {obs['gender']:.4f}")
print(f"  ethnicity modal fraction : {obs['ethnicity']:.4f}")
print(f"  age SD within bin        : {obs['age_sd']:.4f}")

rng = np.random.default_rng(42)
null = {k: [] for k in obs}
for _ in range(2000):
    perm = rng.permutation(P["bin"].values)      # same bin sizes, random membership
    h = homogeneity(perm)
    for k in h: null[k].append(h[k])

print(f"\nPERMUTATION null (2000 reps, bin sizes preserved, membership randomised):")
for k, better in [("gender","greater"),("ethnicity","greater"),("age_sd","less")]:
    arr=np.array(null[k]); o=obs[k]
    p = (arr>=o).mean() if better=="greater" else (arr<=o).mean()
    print(f"  {k:24s} observed {o:.4f}  null mean {arr.mean():.4f}  p = {p:.4f}"
          f"   {'MORE homogeneous' if p<0.05 else 'not distinguishable'}")
