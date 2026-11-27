"""Which definition produces the 'flip'? Compare strict MLR against the
myeloid-to-lymphoid ratio used in the round-4 script, both cohorts, TIL10."""
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

# `python -I` omits this script's own directory from sys.path, so the sibling
# import below fails in isolated mode, which is how code from a downloaded
# deposit ought to be run. Self-contained on purpose: some of these files
# import the sibling before importing anything else.
import os.path as _pathfix_p, sys as _pathfix_s
_pathfix_s.path.insert(0, _pathfix_p.dirname(_pathfix_p.abspath(__file__)))

import os as _os
B = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
LY = ["T.cells.CD4","T.cells.CD8","Tregs","B.cells","NK.cells"]

def report(prop, score, label):
    P = pd.read_csv(prop, sep="\t", index_col=0)
    s = pd.read_csv(score, sep="\t")
    if "participant_id" in s.columns:
        import analysis_set
        s = analysis_set.apply(s, "participant_id", B, quiet=True)
    P = P.loc[s.run.values]
    y = s.y.values
    ly = P[LY].sum(1).values
    for name, num in [("MONOCYTE only", ["Monocytes"]),
                      ("MYELOID (mono+M1+M2+DC)",
                       ["Monocytes","Macrophages.M1","Macrophages.M2","Dendritic.cells"])]:
        mo = P[num].sum(1).values
        r = np.log((mo + 1e-6) / (ly + 1e-6))
        X = sm.add_constant(pd.DataFrame({"r": r}))
        fit = roc_auc_score(y, sm.Logit(y, X).fit(disp=0).predict(X))
        raw = roc_auc_score(y, r)
        print(f"  [{label:7s}] {name:26s} raw AUC={raw:.4f}  logit-fitted AUC={fit:.4f}")

print("TIL10 reference, both cohorts\n")
report(f"{B}/til10_proportions_acs.tsv", f"{B}/risk6_acs.tsv", "ACS")
print()
report(f"{B}/til10_proportions_gc6.tsv", f"{B}/risk6_gc6.tsv", "GC6-74")
print("""
NOTE: a single-covariate logistic fit cannot have AUC below 0.5 -- the fitted
probability is monotone in the covariate, so the logit-fitted value reports
|discrimination| and HIDES direction. The RAW AUC carries the direction.""")
