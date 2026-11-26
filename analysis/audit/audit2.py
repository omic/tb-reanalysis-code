"""Narrower, readable audit: for each paper, print the actual sentences around
the accession, plus any sample-count claim. We classify by reading, not by
keyword presence anywhere in the document."""
import re, glob, os
from xml.etree import ElementTree as ET

def text_of(p):
    try: root = ET.parse(p).getroot()
    except Exception: return ""
    return re.sub(r'\s+', ' ', " ".join(x.strip() for x in root.itertext() if x and x.strip()))

ACC = re.compile(r'GSE79362|SRP071965', re.I)
COUNT = re.compile(r'\b(\d{2,4})\s+(?:samples?|subjects?|participants?|individuals?|adolescents?|progressors?|donors?)\b', re.I)

for p in sorted(glob.glob("ft/*.xml")):
    pid = os.path.basename(p)[:-4]
    t = text_of(p)
    if not ACC.search(t): continue
    # sentences containing the accession
    sents = re.split(r'(?<=[.;])\s+', t)
    hits = [s for s in sents if ACC.search(s)]
    if not hits: continue
    print(f"\n{'='*100}\nPMC{pid}")
    for s in hits[:3]:
        print(f"  ACC> {s[:300]}")
    # sample counts mentioned anywhere (to see what N they analysed)
    cnts = {}
    for m in COUNT.finditer(t):
        cnts[m.group(0).lower()] = cnts.get(m.group(0).lower(), 0) + 1
    top = sorted(cnts.items(), key=lambda kv:-kv[1])[:6]
    if top: print(f"  COUNTS> {top}")
