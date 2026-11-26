"""Audit published reanalyses of GSE79362/SRP071965 for the three errors.

Conservative by design: we classify only what the text states. A paper is
counted as 'uses ACS sample-level data' only if it names the accession in a
methods/data context, and as 'repeated-sampling aware' only if it explicitly
mentions subject/participant-level handling.
"""
import re, glob, json, os
from xml.etree import ElementTree as ET

def text_of(p):
    try:
        t = ET.parse(p); root = t.getroot()
    except Exception:
        return ""
    return " ".join(x.strip() for x in root.itertext() if x and x.strip())

ACC = re.compile(r'GSE79362|SRP071965', re.I)
# explicit awareness of the repeated-sampling / participant structure
AWARE = re.compile(
    r'\b(mixed[- ]effects?|mixed model|random effect|repeated measure|'
    r'longitudinal model|per[- ]participant|per[- ]subject|one sample per|'
    r'participant[- ]level|subject[- ]level|clustered standard error|'
    r'generali[sz]ed estimating|GEE|within[- ]subject|paired by subject|'
    r'grouped by (?:subject|participant|donor)|unique (?:subjects?|participants?|donors?))\b', re.I)
# language indicating runs/samples treated as the unit
RUNUNIT = re.compile(
    r'\b(\d{3})\s+(?:samples?|RNA-?seq samples?|specimens?)\b', re.I)
BIN = re.compile(r'\bbin\b', re.I)
BINTIME = re.compile(r'bin[^.]{0,60}\b(time|timepoint|visit|month|interval|window)\b', re.I)
# deconvolution / cell composition reuse
DECONV = re.compile(r'\b(CIBERSORT|deconvolut|xCell|quanTIseq|LM22|cell[- ]type (?:fraction|proportion|composition))\b', re.I)

rows = []
for p in sorted(glob.glob("ft/*.xml")):
    pid = os.path.basename(p)[:-4]
    t = text_of(p)
    if not t:
        continue
    acc_hits = len(ACC.findall(t))
    if acc_hits == 0:
        continue
    # context around the accession
    ctx = " ".join(t[max(0,m.start()-600):m.end()+600] for m in ACC.finditer(t))
    rows.append(dict(
        pmc=pid, chars=len(t), acc=acc_hits,
        aware=bool(AWARE.search(t)),
        aware_terms=sorted(set(x.group(0).lower() for x in AWARE.finditer(t)))[:4],
        n355="355" in ctx,
        bin=bool(BIN.search(ctx)),
        bintime=bool(BINTIME.search(t)),
        deconv=bool(DECONV.search(t)),
    ))

print(f"papers naming the accession in full text: {len(rows)}\n")
print(f"  {'PMC':<12}{'acc':>4}{'355?':>6}{'aware':>7}{'bin':>5}{'deconv':>8}  terms")
for r in sorted(rows, key=lambda r: (-r['acc'])):
    print(f"  {r['pmc']:<12}{r['acc']:>4}{str(r['n355']):>6}{str(r['aware']):>7}"
          f"{str(r['bin']):>5}{str(r['deconv']):>8}  {','.join(r['aware_terms'])[:52]}")

n = len(rows)
print(f"\n--- summary over {n} papers naming the accession ---")
print(f"  mention 355 near the accession   : {sum(r['n355'] for r in rows)}")
print(f"  ANY repeated-sampling language   : {sum(r['aware'] for r in rows)}")
print(f"  no such language anywhere        : {sum(not r['aware'] for r in rows)}")
print(f"  mention 'bin' near accession     : {sum(r['bin'] for r in rows)}")
print(f"  bin described as time/visit      : {sum(r['bintime'] for r in rows)}")
print(f"  do deconvolution / composition   : {sum(r['deconv'] for r in rows)}")
json.dump(rows, open("audit_rows.json","w"), indent=1)
