"""Both permutation specifications at 4000 replicates, from one matched run.

The four-term RISK6geo and six-term surrogate specifications are evaluated on the
SAME participant-level permutation of outcome, at 4000 replicates from a generator
seeded at the start of the loop, over the 142-participant analysis set. Estimators
are the paper's: a run-level likelihood-ratio test against chi-square, and
statsmodels' clustered covariance with a manual Wald statistic against chi-square,
formed as gt_cluster.py forms it.

This script exists because the two specifications' rates were previously taken from
two different sources. The four-term rates came from figure_inputs.py, whose
permutations draw from a module-level generator already advanced by the
cross-validation and bootstrap that run before them, so its rates depended on how
much work preceded them. The six-term rates had no identifiable source at this
permutation count. Both now come from here.

Writes JSON so the manuscript, README and card quote the run rather than a
transcription. Output defaults to data/perm_matched_4k.json in this repository.
"""
import os, gzip, json, io
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm

# `python -I` omits this script's own directory from sys.path, so the sibling
# import below fails in isolated mode, which is how code from a downloaded
# deposit ought to be run. Same repair as the other scripts here.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))
import analysis_set

B = os.environ["TB_DATA_DIR"]; AC = f"{B}/acs_recount"
_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.environ.get("MATCHED_OUT", os.path.join(_REPO, "data", "perm_matched_4k.json"))
NPERM = int(os.environ.get("NPERM", "4000")); SEED = int(os.environ.get("SEED", "101"))

ss = pd.read_csv(f"{AC}/acs_samplesheet.tsv", sep="\t")
pm = pd.read_csv(f"{AC}/acs_participant_map.tsv", sep="\t")
meta = ss.merge(pm, on="run", how="inner")
meta["y"] = meta["group"].str.contains("case").astype(int)
meta = analysis_set.apply(meta, "participant_id", B).reset_index(drop=True)

# ---- four-term RISK6geo specification (pseudo_risk6_4k.py) ----
r = pd.read_csv(f"{B}/risk6_acs.tsv", sep="\t")
meta = meta.merge(r[["run", "risk6"]], on="run", how="inner").reset_index(drop=True)
meta["risk6_z"] = (meta.risk6 - meta.risk6.mean()) / meta.risk6.std(ddof=0)
L = pd.read_csv(f"{B}/til10_proportions_acs.tsv", sep="\t", index_col=0).loc[meta.run.values]
grp = {"T.cells.CD4":"T","T.cells.CD8":"T","Tregs":"T","B.cells":"B","NK.cells":"NK",
       "Neutrophils":"Neu","Monocytes":"My","Macrophages.M1":"My","Macrophages.M2":"My",
       "Dendritic.cells":"My"}
C4 = pd.DataFrame({k: L[[c for c in L.columns if grp.get(c) == k]].sum(axis=1)
                   for k in ["T","B","NK","Neu","My"]})
C4 = C4.div(C4.sum(axis=1), axis=0)
CT4 = ["T","B","NK","Neu"]                     # My is reference
for c in CT4: meta["c4_" + c] = C4[c].values

# ---- six-term surrogate specification (gt_cluster.py) ----
with gzip.open(f"{AC}/gene_sums.gz", "rt") as fh:
    expr = pd.read_csv(fh, sep="\t", comment="#", index_col=0)
expr.columns = [c.strip() for c in expr.columns]
lcpm = np.log2(expr.divide(expr.sum(axis=0), axis=1) * 1e6 + 1.0)
lcpm.index = [g.split('.')[0] for g in lcpm.index]
ACS16 = {"GBP5":1,"FCGR1A":1,"FCGR1B":1,"SERPING1":1,"TUBGCP6":1,"TRAFD1":1,"STAT1":1,
         "GBP1":1,"GBP2":1,"GBP4":1,"SCARF1":1,"BATF2":1,"ETV7":1,"TAP1":1,"SEPT4":1,"ANKRD22":1}
SYM2ENS = {"GBP5":"ENSG00000154451","FCGR1A":"ENSG00000150337","FCGR1B":"ENSG00000198019",
 "SERPING1":"ENSG00000088992","TUBGCP6":"ENSG00000128159","TRAFD1":"ENSG00000135148",
 "STAT1":"ENSG00000115415","GBP1":"ENSG00000117228","GBP2":"ENSG00000162645",
 "GBP4":"ENSG00000162654","SCARF1":"ENSG00000074660","BATF2":"ENSG00000168062",
 "ETV7":"ENSG00000010030","TAP1":"ENSG00000168394","ANKRD22":"ENSG00000152766",
 "SEPT4":"ENSG00000108387"}
MARK = {"T_cell":["ENSG00000010610","ENSG00000167286"],"B_cell":["ENSG00000177455","ENSG00000156738"],
 "NK":["ENSG00000115308","ENSG00000149294"],"Monocyte":["ENSG00000170458","ENSG00000203747"],
 "Neutrophil":["ENSG00000163563","ENSG00000197561"],"Erythroid":["ENSG00000158578","ENSG00000244734"],
 "Platelet":["ENSG00000163736","ENSG00000163737"]}
avail = set(lcpm.index)
used = {s: e for s, e in SYM2ENS.items() if e in avail}
X = lcpm[meta["run"].tolist()]
z = X.loc[[used[s] for s in used]].T
z = (z - z.mean()) / z.std(ddof=0)
meta["acs_z0"] = (z.values * np.array([ACS16[s] for s in used])).mean(axis=1)
meta["acs_z"] = (meta.acs_z0 - meta.acs_z0.mean()) / meta.acs_z0.std(ddof=0)
comp = {}
for ct, gl in MARK.items():
    gg = [g for g in gl if g in avail]
    if gg: comp[ct] = (2 ** X.loc[gg] - 1).clip(lower=0).sum(axis=0).values
C6 = pd.DataFrame(comp); C6 = C6.div(C6.sum(axis=1), axis=0)
CT6 = [c for c in C6.columns if c != "Monocyte"]       # Monocyte is reference
for c in CT6: meta["c6_" + c] = C6[c].values

print("ACS genes mapped: %d/16" % len(used))
print("six-term cell types: %s  -> %d tested terms" % (list(C6.columns), len(CT6)))
print("four-term tested terms: %d" % len(CT4))
print("runs=%d participants=%d cases(participant)=%d"
      % (len(meta), meta.participant_id.nunique(),
         meta.groupby("participant_id")["y"].max().sum()))

SPECS = {}
for name, score, cols in (("four_term_risk6geo", "risk6_z", ["c4_" + c for c in CT4]),
                          ("six_term_surrogate", "acs_z",  ["c6_" + c for c in CT6])):
    Xf = sm.add_constant(meta[[score] + cols]); Xr = sm.add_constant(meta[[score]])
    idx = [Xf.columns.get_loc(c) for c in cols]
    R = np.zeros((len(idx), Xf.shape[1]))
    for i, j in enumerate(idx): R[i, j] = 1
    SPECS[name] = dict(Xf=Xf.values, Xr=Xr.values, R=R, q=len(idx))

g = meta.participant_id.values
def run_level_p(yy, sp):
    try:
        f2 = sm.Logit(yy, sp["Xf"]).fit(disp=0); f1 = sm.Logit(yy, sp["Xr"]).fit(disp=0)
        return stats.chi2.sf(2 * (f2.llf - f1.llf), sp["q"])
    except Exception: return np.nan
def clustered_p(yy, sp):
    try:
        f = sm.Logit(yy, sp["Xf"]).fit(cov_type="cluster", cov_kwds={"groups": g}, disp=0)
        b, V, R = np.asarray(f.params), np.asarray(f.cov_params()), sp["R"]
        W = float(b @ R.T @ np.linalg.inv(R @ V @ R.T) @ R @ b)
        return stats.chi2.sf(W, sp["q"])
    except Exception: return np.nan

obs = {k: {"run_level_p": float(run_level_p(meta.y.values, sp)),
           "clustered_p": float(clustered_p(meta.y.values, sp))} for k, sp in SPECS.items()}
print("\nOBSERVED:"); print(json.dumps(obs, indent=2))

pout = meta.groupby("participant_id")["y"].max()
rng = np.random.default_rng(SEED)
acc = {k: {"run_level": [0, 0], "clustered": [0, 0]} for k in SPECS}
print("\n%d permutations, seed %d, both specifications on the same draw" % (NPERM, SEED))
for i in range(NPERM):
    perm = rng.permutation(pout.values); m = dict(zip(pout.index.values, perm))
    yy = np.array([m[p] for p in g])
    if yy.sum() < 5 or yy.sum() == len(yy): continue
    for k, sp in SPECS.items():
        pr = run_level_p(yy, sp)
        if not np.isnan(pr): acc[k]["run_level"][1] += 1; acc[k]["run_level"][0] += (pr < 0.05)
        pc = clustered_p(yy, sp)
        if not np.isnan(pc): acc[k]["clustered"][1] += 1; acc[k]["clustered"][0] += (pc < 0.05)

with io.open(OUT + ".txt", "w", encoding="utf-8") as fh:
    for _k in acc:
        for _w in ("run_level", "clustered"):
            _r, _n = int(acc[_k][_w][0]), int(acc[_k][_w][1])
            fh.write("%s %s rej=%d n=%d rate=%.4f" % (_k, _w, _r, _n, 100.0 * _r / _n) + chr(10))
            print("  RAW %-20s %-10s rej=%d n=%d rate=%.4f" % (_k, _w, _r, _n, 100.0 * _r / _n))

res = {"permutations": NPERM, "seed": SEED, "runs": int(len(meta)),
       "participants": int(meta.participant_id.nunique()),
       "estimator": "statsmodels cov_type=cluster, manual Wald vs chi2",
       "observed": obs, "specifications": {}}
for k in SPECS:
    e = {"tested_terms": int(SPECS[k]["q"])}
    for which in ("run_level", "clustered"):
        rej, n = int(acc[k][which][0]), int(acc[k][which][1])
        ph = rej / n; h = 1.96 * np.sqrt(ph * (1 - ph) / n)
        e[which] = {"rate_pct": round(100 * ph, 1), "ci_pct": [round(100 * (ph - h), 1), round(100 * (ph + h), 1)],
                    "rejections": rej, "replicates": n, "rate_exact": round(100 * ph, 4)}
    e["inflation_run_level_x"] = round(e["run_level"]["rate_exact"] / 5.0, 1)
    res["specifications"][k] = e
print("\n" + json.dumps(res["specifications"], indent=2, default=int))
io.open(OUT, "w", encoding="utf-8").write(json.dumps(res, indent=2, default=int) + "\n")
print("\nwrote " + OUT)
