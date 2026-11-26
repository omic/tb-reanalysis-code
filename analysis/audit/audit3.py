"""Targeted read: for papers that reanalyse ACS sample-level expression,
pull the sentences that reveal the ANALYSIS UNIT (samples vs participants)."""
import re, glob, os
from xml.etree import ElementTree as ET

def text_of(p):
    try: root = ET.parse(p).getroot()
    except Exception: return ""
    return re.sub(r'\s+',' '," ".join(x.strip() for x in root.itertext() if x and x.strip()))

# papers that from audit2 clearly use ACS sample-level expression data
TARGETS = ["7066850","7033432","13370468","11063471","11191245","12992532",
           "13518882","13733851","6414221","7248089","7547102","12101067","11291275"]

UNIT = re.compile(
 r'[^.]*\b(?:all available samples?|each sample|per sample|sample[- ]level|'
 r'n\s*=\s*\d+\s*samples?|\d+\s+samples?|every sample|independent samples?|'
 r'one sample per|earliest time[- ]?point|baseline sample|first sample|'
 r'mixed[- ]effects?|random effect|repeated measure|per participant|'
 r'per subject|subject[- ]level|participant[- ]level|unique (?:subject|participant|donor))\b[^.]*\.', re.I)

for pid in TARGETS:
    p = f"ft/PMC{pid}.xml" if os.path.exists(f"ft/PMC{pid}.xml") else f"ft/{pid}.xml"
    if not os.path.exists(p): 
        print(f"-- {pid}: no file"); continue
    t = text_of(p)
    if not t: continue
    print(f"\n{'='*100}\nPMC{pid}")
    seen=set()
    for m in list(UNIT.finditer(t))[:400]:
        s = m.group(0).strip()
        if len(s) < 40 or len(s) > 340: continue
        k = s[:70]
        if k in seen: continue
        seen.add(k)
        print(f"   > {s[:300]}")
        if len(seen) >= 6: break
