"""Re-verify Findings 1 and 3 from the deposited metadata, since the
restructured paper now leads with them."""
import pandas as pd

import os as _os
BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
ss = pd.read_csv(f"{BASE}/acs_recount/acs_samplesheet.tsv", sep="\t")
pm = pd.read_csv(f"{BASE}/acs_recount/acs_participant_map.tsv", sep="\t")
d = ss.merge(pm, on="run", how="inner")
d["y"] = d.group.str.contains("case").astype(int)

print("=== FINDING 1: participant recovery ===")
print(f"  runs                : {len(d)}")
print(f"  participants        : {d.participant_id.nunique()}")
conf = d.groupby("participant_id")["y"].nunique()
print(f"  case/control CONFLICTS: {(conf > 1).sum()}   (must be 0)")
cs = d[d.y == 1]; ct = d[d.y == 0]
print(f"  progressor    : {len(cs)} samples / {cs.participant_id.nunique()} participants"
      f" = {len(cs)/cs.participant_id.nunique():.2f}")
print(f"  non-progressor: {len(ct)} samples / {ct.participant_id.nunique()} participants"
      f" = {len(ct)/ct.participant_id.nunique():.2f}")

print("\n=== FINDING 3: is `bin` a timepoint or a matched set? ===")
pb = d.groupby("participant_id")["bin"].nunique()
print(f"  participants mapping to EXACTLY ONE bin: {(pb == 1).sum()} / {len(pb)}")
print(f"  bin values: {d['bin'].min()}-{d['bin'].max()}, n={d['bin'].nunique()}")
comp = d.groupby("bin").apply(
    lambda x: pd.Series({
        "prog_participants": x[x.y == 1].participant_id.nunique(),
        "ctrl_participants": x[x.y == 0].participant_id.nunique()}),
    include_groups=False)
print(f"  mean progressor participants per bin : {comp.prog_participants.mean():.2f}")
print(f"  mean control    participants per bin : {comp.ctrl_participants.mean():.2f}")
print(f"  bins with ZERO progressors           : {(comp.prog_participants == 0).sum()}")
# a real timepoint would correlate with sampling day
if "day" in d.columns:
    print("  day column present")
else:
    print("  (no day column in samplesheet; day range comes from GEO visit labels)")
