"""Reviewer item: the audit needs a stated protocol and a verifiable table.
Emit a supplementary table listing EVERY retrieved record with its
classification and the passage the classification rests on."""
import os as _os
_BASE = _os.environ.get("TB_DATA_DIR", _os.path.dirname(_os.path.abspath(__file__)))
import re, glob, os, json, csv
from xml.etree import ElementTree as ET

def text_of(p):
    try: root=ET.parse(p).getroot()
    except Exception: return ""
    return re.sub(r'\s+',' '," ".join(x.strip() for x in root.itertext() if x and x.strip()))

ACC=re.compile(r'GSE79362|SRP071965', re.I)
# A: analysis-unit statements
INDEP=re.compile(r'[^.]*\b(?:considered as an independent sample|as independent samples?|'
                 r'each time ?point was (?:considered|treated)|treated as independent)\b[^.]*\.', re.I)
REDUCE=re.compile(r'[^.]*\b(?:earliest time[- ]?point|one (?:baseline )?sample per (?:participant|subject)|'
                  r'baseline sample per|retained one)\b[^.]*\.', re.I)
GROUPED=re.compile(r"[^.]*\b(?:same held-out fold|grouped by (?:subject|participant)|"
                   r"subject'?s samples partitioned|mixed[- ]effects?|random effects?)\b[^.]*\.", re.I)
# does the paper reanalyse ACS sample-level expression?
REUSE=re.compile(r'(training|validation|discovery|cohort|dataset|samples|expression|'
                 r'signature|score|AUC|deconvolut)', re.I)

meta=json.load(open("summ.json"))["result"]
rows=[]
for p in sorted(glob.glob("ft/*.xml")):
    pid=os.path.basename(p)[:-4]
    t=text_of(p)
    if not t: 
        rows.append(dict(pmc=pid,year="",journal="",acc_hits=0,klass="not retrievable",passage=""))
        continue
    hits=ACC.findall(t)
    sents=[s for s in re.split(r'(?<=[.;])\s+',t) if ACC.search(s)]
    ctx=" ".join(sents)
    m=meta.get(pid,{})
    # classification
    if not hits:
        k="accession not in full text"; q=""
    elif not any(REUSE.search(s) for s in sents):
        k="cites accession, no sample-level reuse"; q=(sents[0][:200] if sents else "")
    else:
        mi,mr,mg = INDEP.search(t), REDUCE.search(t), GROUPED.search(t)
        if mi:   k, q = "states samples treated as independent", mi.group(0)[:260]
        elif mr: k, q = "reduces to one sample per participant", mr.group(0)[:260]
        elif mg: k, q = "groups by subject (CV or mixed model)", mg.group(0)[:260]
        else:    k, q = "reanalyses data; analysis unit not stated", (sents[0][:200] if sents else "")
    rows.append(dict(pmc=pid, year=m.get("pubdate","")[:4],
                     journal=m.get("fulljournalname","")[:40],
                     acc_hits=len(hits), klass=k, passage=q.strip()))

with open(f"{_BASE}/supplementary_audit_table.csv","w",newline="") as fh:
    w=csv.DictWriter(fh, fieldnames=["pmc","year","journal","acc_hits","klass","passage"])
    w.writeheader(); w.writerows(rows)

from collections import Counter
c=Counter(r["klass"] for r in rows)
print(f"records: {len(rows)}\n")
for k,v in c.most_common(): print(f"  {v:>3}  {k}")
print(f"\nwrote {_BASE}/supplementary_audit_table.csv")
