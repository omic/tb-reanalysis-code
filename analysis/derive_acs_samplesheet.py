"""Build acs_samplesheet.tsv from GSE79362's GEO series matrix.

The card's analysis/README.md says this file is "derived from the GEO series
characteristics for GSE79362" but ships no command for it (unlike the GC6 sheet,
which has an explicit awk recipe). Writing it here so the chain is reproducible.

Join key: the recount3 metadata carries the GSM id inside experiment_title
("GSM2093170: Non-progressor (...)"), so GSM -> run comes from there.
"""
import gzip, re, urllib.request, csv, collections, sys

# 1. GSM -> run, from the recount3 metadata we already have
with gzip.open("acs_recount/meta.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    ti = [i for i, h in enumerate(hdr) if "experiment_title" in h][0]
    ri = [i for i, h in enumerate(hdr) if h == "external_id" or h == "run_acc"]
    rows = [l.rstrip("\n").split("\t") for l in fh]
# find the run column: the one whose values look like SRR\d+
run_i = None
for i, h in enumerate(hdr):
    vals = [r[i] for r in rows[:5] if i < len(r)]
    if vals and all(re.match(r"^SRR\d+$", v or "") for v in vals):
        run_i = i; break
assert run_i is not None, f"no SRR column found in {hdr}"
gsm2run = {}
for r in rows:
    m = re.match(r"(GSM\d+)", r[ti])
    if m:
        gsm2run[m.group(1)] = r[run_i]
print(f"  GSM->run pairs from recount3: {len(gsm2run)}")

# 2. characteristics from the GEO series matrix
url = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE79nnn/GSE79362/matrix/"
       "GSE79362_series_matrix.txt.gz")
raw = gzip.decompress(urllib.request.urlopen(url, timeout=300).read()).decode("utf-8", "replace")
def field(key):
    out = []
    for line in raw.splitlines():
        if line.startswith(key):
            out.append(re.findall(r'"([^"]*)"', line))
    return out
gsms = field("!Sample_geo_accession")[0]
chars = field("!Sample_characteristics_ch1")
print(f"  GEO samples: {len(gsms)}   characteristic rows: {len(chars)}")

# map each characteristic row to a column name from its own "key: value"
cols = {}
for row in chars:
    keys = {v.split(":", 1)[0].strip().lower() for v in row if ":" in v}
    if len(keys) == 1:
        k = keys.pop()
        cols[k] = [v.split(":", 1)[1].strip() if ":" in v else "" for v in row]
print(f"  characteristic keys: {sorted(cols)}")

WANT = {"group": ["group"], "bin": ["bin"], "age": ["age"],
        "gender": ["gender", "sex"], "ethnicity": ["ethnicity", "race"],
        "qft": ["qft"], "tst": ["tst"]}
resolved = {}
for out_name, aliases in WANT.items():
    for a in aliases:
        if a in cols:
            resolved[out_name] = cols[a]; break
print(f"  resolved: {sorted(resolved)}   missing: {sorted(set(WANT)-set(resolved))}")

with open("acs_recount/acs_samplesheet.tsv", "w", newline="") as fh:
    names = ["run"] + [k for k in WANT if k in resolved]
    w = csv.writer(fh, delimiter="\t"); w.writerow(names)
    n = 0
    for i, gsm in enumerate(gsms):
        run = gsm2run.get(gsm)
        if not run:
            continue
        w.writerow([run] + [resolved[k][i] for k in WANT if k in resolved]); n += 1
print(f"  wrote {n} rows -> acs_recount/acs_samplesheet.tsv")
