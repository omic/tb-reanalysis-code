"""Reviewer point 1: repeat the analysis in an INDEPENDENT cohort.

GC6-74 household contacts (SRP098758 / GSE94438, Suliman 2018), taken from recount3
with the same G026/GENCODE v26 quantification as the discovery cohort. The ACS
16-gene signature was NOT trained on these samples, so it is not an advantaged
incumbent here.

Same pipeline as the discovery analysis: ACS score, two composition estimates,
nested logistic models, participant-clustered inference, participant-grouped CV.
"""
import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import gzip
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
import statsmodels.api as sm

BASE = BASE

# ---------------------------------------------------------------- metadata
ss = pd.read_csv(f"{BASE}/gc6/samplesheet_raw.tsv", sep="\t", header=None,
                 names=["run", "subject", "group", "site", "age", "sex"])
ss = ss[ss.group.isin(["case (TB)", "Control"])].copy()
ss["y"] = (ss.group == "case (TB)").astype(int)
print(f"GC6-74: {len(ss)} samples, {ss.subject.nunique()} subjects, "
      f"{ss.y.sum()} case / {(1-ss.y).sum()} control")
pp = ss.groupby("subject")["y"].agg(["max", "size"])
cs, ct = pp[pp["max"] == 1]["size"], pp[pp["max"] == 0]["size"]
print(f"  cases   : {cs.sum()} samples / {len(cs)} subjects = {cs.mean():.2f}")
print(f"  controls: {ct.sum()} samples / {len(ct)} subjects = {ct.mean():.2f}")

# ---------------------------------------------------------------- expression
with gzip.open(f"{BASE}/gc6/gene_sums.gz", "rt") as fh:
    expr = pd.read_csv(fh, sep="\t", comment="#", index_col=0)
expr.index = [i.split(".")[0] for i in expr.index]
print(f"expression matrix: {expr.shape}")

cols = [r for r in ss.run if r in expr.columns]
print(f"runs matched to matrix: {len(cols)}/{len(ss)}")
ss = ss[ss.run.isin(cols)].reset_index(drop=True)

lib = expr.sum(axis=0)
cpm = expr.divide(lib, axis=1) * 1e6
lcpm = np.log2(cpm + 1.0)

# ---------------------------------------------------------------- ACS signature
ACS16 = {"GBP5": 1, "FCGR1A": 1, "FCGR1B": 1, "SERPING1": 1, "TUBGCP6": 1, "TRAFD1": 1,
         "STAT1": 1, "GBP1": 1, "GBP2": 1, "GBP4": 1, "SCARF1": 1, "BATF2": 1,
         "ETV7": 1, "TAP1": 1, "SEPT4": 1, "ANKRD22": 1}
SYM2ENS = {"GBP5": "ENSG00000154451", "FCGR1A": "ENSG00000150337", "FCGR1B": "ENSG00000198019",
           "SERPING1": "ENSG00000088992", "TUBGCP6": "ENSG00000128159", "TRAFD1": "ENSG00000135148",
           "STAT1": "ENSG00000115415", "GBP1": "ENSG00000117228", "GBP2": "ENSG00000162645",
           "GBP4": "ENSG00000162654", "SCARF1": "ENSG00000074660", "BATF2": "ENSG00000168062",
           "ETV7": "ENSG00000010030", "TAP1": "ENSG00000168394", "ANKRD22": "ENSG00000152766",
           "SEPT4": "ENSG00000108387"}
avail = set(lcpm.index)
used = {s: e for s, e in SYM2ENS.items() if e in avail}
print(f"ACS genes recovered: {len(used)}/16" +
      ("" if len(used) == 16 else f"  missing={sorted(set(SYM2ENS)-set(used))}"))

X = lcpm[ss.run.tolist()]
z = X.loc[[used[s] for s in used]].T
z = (z - z.mean()) / z.std(ddof=0)
signs = np.array([ACS16[s] for s in used])
acs = (z.values * signs).mean(axis=1)
ss["acs_z"] = (acs - acs.mean()) / acs.std(ddof=0)

# ---------------------------------------------------------------- composition
MARK = {"T_cell": ["ENSG00000010610", "ENSG00000167286"],
        "B_cell": ["ENSG00000177455", "ENSG00000156738"],
        "NK": ["ENSG00000115308", "ENSG00000149294"],
        "Monocyte": ["ENSG00000170458", "ENSG00000203747"],
        "Neutrophil": ["ENSG00000163563", "ENSG00000197561"],
        "Erythroid": ["ENSG00000158578", "ENSG00000244734"],
        "Platelet": ["ENSG00000163736", "ENSG00000163737"]}
comp = {}
for ct_, gl in MARK.items():
    gg = [g_ for g_ in gl if g_ in avail]
    if gg:
        comp[ct_] = (2 ** X.loc[gg] - 1).clip(lower=0).sum(axis=0)
C = pd.DataFrame(comp)
C = C.div(C.sum(axis=1), axis=0)
CT = [c for c in C.columns if c != "Monocyte"]
for c in C.columns:
    ss[c] = C[c].values
print(f"composition: {list(C.columns)}")

y = ss.y.values
g = ss.subject.values
uq = np.unique(g)

A = sm.add_constant(ss[["acs_z"]])
B = sm.add_constant(ss[["acs_z"] + CT])
Conly = sm.add_constant(ss[CT])

print("\n" + "=" * 72)
print("VALIDATION IN GC6-74 — the signature was NOT trained here")
print("=" * 72)

f1 = sm.Logit(y, A).fit(disp=0)
f2 = sm.Logit(y, B).fit(disp=0)
fc = sm.Logit(y, Conly).fit(disp=0)
a1 = roc_auc_score(y, f1.predict(A))
a2 = roc_auc_score(y, f2.predict(B))
ac = roc_auc_score(y, fc.predict(Conly))
print(f"\nIn-sample:")
print(f"  composition only   AUC = {ac:.4f}")
print(f"  ACS signature only AUC = {a1:.4f}   <- out-of-cohort application")
print(f"  ACS + composition  AUC = {a2:.4f}   dAUC = {a2-a1:+.4f}")

lr = 2 * (f2.llf - f1.llf)
print(f"  naive LRT = {lr:.2f} df={len(CT)} p = {stats.chi2.sf(lr,len(CT)):.5f}")

f2c = sm.Logit(y, B).fit(cov_type="cluster", cov_kwds={"groups": g}, disp=0)
idx = [B.columns.get_loc(c) for c in CT]
R = np.zeros((len(idx), B.shape[1]))
for i, j in enumerate(idx):
    R[i, j] = 1
b, V = f2c.params.values, f2c.cov_params().values
W = float(b @ R.T @ np.linalg.inv(R @ V @ R.T) @ R @ b)
print(f"  subject-clustered Wald = {W:.2f} df={len(idx)} p = {stats.chi2.sf(W,len(idx)):.4f}")
print(f"  ACS beta (clustered)   = {f2c.params['acs_z']:.3f} SE {f2c.bse['acs_z']:.3f}")

# ---------------------------------------------------------------- out-of-sample
def cv_auc(cols, reps=20, folds=5, seed=3):
    rng = np.random.default_rng(seed)
    out = []
    for r in range(reps):
        order = rng.permutation(len(uq))
        pm = {p: i for i, p in enumerate(uq[order])}
        grp = np.array([pm[p] for p in g])
        gk = GroupKFold(n_splits=folds)
        oof = np.full(len(y), np.nan)
        for tr, te in gk.split(ss, y, groups=grp):
            if y[tr].sum() < 5:
                continue
            Xtr_raw = ss.iloc[tr][cols].values.astype(float)
            Xte_raw = ss.iloc[te][cols].values.astype(float)
            mu, sd = Xtr_raw.mean(0), Xtr_raw.std(0, ddof=0)
            sd[sd == 0] = 1.0
            try:
                m = sm.Logit(y[tr], sm.add_constant((Xtr_raw - mu) / sd)).fit(disp=0)
                oof[te] = m.predict(sm.add_constant((Xte_raw - mu) / sd, has_constant="add"))
            except Exception:
                continue
        ok = ~np.isnan(oof)
        if ok.sum() > 50 and y[ok].sum() > 5:
            out.append(roc_auc_score(y[ok], oof[ok]))
    return np.array(out)

cv1 = cv_auc(["acs_z"])
cv2 = cv_auc(["acs_z"] + CT)
cvc = cv_auc(CT)
n = min(len(cv1), len(cv2))
d = cv2[:n] - cv1[:n]
print(f"\nOut-of-sample (subject-grouped 5-fold CV, 20 repeats):")
print(f"  composition only   CV-AUC = {cvc.mean():.4f}")
print(f"  ACS signature only CV-AUC = {cv1.mean():.4f}")
print(f"  ACS + composition  CV-AUC = {cv2.mean():.4f}")
print(f"  dAUC = {d.mean():+.4f}  95% CI [{np.percentile(d,2.5):+.4f}, {np.percentile(d,97.5):+.4f}]"
      f"  helps {100*(d>0).mean():.0f}%")

# ---------------------------------------------------------------- correct null
print(f"\nPermutation null at this operating point (composition permuted across subjects):")
rng = np.random.default_rng(29)
blocks = {p: np.where(g == p)[0] for p in uq}
null = []
for _ in range(500):
    order = rng.permutation(len(uq))
    sh = ss[CT].copy()
    for dst, s in zip(uq, [uq[i] for i in order]):
        di, si = blocks[dst], blocks[s]
        sh.iloc[di] = ss[CT].iloc[np.resize(si, len(di))].values
    s2 = ss.copy()
    for c in CT:
        s2[c] = sh[c].values
    try:
        BB = sm.add_constant(s2[["acs_z"] + CT])
        q2 = sm.Logit(y, BB).fit(disp=0)
        null.append(roc_auc_score(y, q2.predict(BB)) - a1)
    except Exception:
        continue
null = np.array(null)
obs = a2 - a1
print(f"  null dAUC mean = {null.mean():+.4f}  95th pct = {np.percentile(null,95):+.4f}")
print(f"  observed {obs:+.4f} -> empirical p = {(null>=obs).mean():.4f} "
      f"(percentile {100*(null<obs).mean():.0f})")

print("\n" + "=" * 72)
print("DISCOVERY (ACS) vs VALIDATION (GC6-74)")
print("=" * 72)
print(f"  {'quantity':34s} {'ACS':>12s} {'GC6-74':>12s}")
print(f"  {'composition only AUC':34s} {0.710:>12.3f} {ac:>12.3f}")
print(f"  {'ACS signature AUC':34s} {0.806:>12.3f} {a1:>12.3f}")
print(f"  {'in-sample dAUC':34s} {0.0132:>+12.4f} {obs:>+12.4f}")
print(f"  {'out-of-sample dAUC':34s} {-0.0234:>+12.4f} {d.mean():>+12.4f}")
print(f"  {'clustered joint-test p':34s} {0.083:>12.3f} {stats.chi2.sf(W,len(idx)):>12.3f}")
