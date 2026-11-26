"""Verify the claim about day labels in sample titles before it stays in the paper."""
import re, gzip
ts=[]
with gzip.open("gse79362_matrix.txt.gz","rt") as fh:
    for line in fh:
        if line.startswith("!Sample_title"):
            ts=[x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            break
print(f"sample titles: {len(ts)}")
pat = re.compile(r'(DAY\s*\d+|D0?\d{2,3}(?=[uU]))', re.I)
hit = [t for t in ts if pat.search(t)]
print(f"titles with a recognisable day token: {len(hit)}  ({100*len(hit)/len(ts):.1f}%)")
print(f"titles WITHOUT one:                   {len(ts)-len(hit)}  ({100*(len(ts)-len(hit))/len(ts):.1f}%)")
import collections
forms = collections.Counter()
for t in ts:
    m = pat.search(t)
    forms[ (m.group(0).upper()[:3] if m else "NONE") ] += 1
print("\ntoken form counts:", dict(forms))
print("\nexamples WITH:")
for t in hit[:5]: print("   ", t)
print("examples WITHOUT:")
for t in [t for t in ts if not pat.search(t)][:5]: print("   ", t)
