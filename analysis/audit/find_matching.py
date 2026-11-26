"""Point 3: what do papers using these samples say about the matching design?"""
import re, glob, os
from xml.etree import ElementTree as ET
def text_of(p):
    try: root=ET.parse(p).getroot()
    except Exception: return ""
    return re.sub(r'\s+',' '," ".join(x.strip() for x in root.itertext() if x and x.strip()))

PAT = re.compile(r'[^.]*\b(match(?:ed|ing))\b[^.]{0,260}\.', re.I)
KEY = re.compile(r'\b(matched (?:control|non-?progressor|by)|1:2|two controls|'
                 r'matched set|matched on|age,? (?:sex|gender)[^.]{0,40}match)\b', re.I)
for p in sorted(glob.glob("ft/*.xml")):
    t = text_of(p)
    if not t or not re.search(r'GSE79362|SRP071965|adolescent cohort', t, re.I): continue
    hits=[m.group(0).strip() for m in PAT.finditer(t) if KEY.search(m.group(0))]
    hits=[h for h in hits if 50 < len(h) < 330]
    if not hits: continue
    print(f"\n=== PMC{os.path.basename(p)[:-4]} ===")
    seen=set()
    for h in hits[:4]:
        if h[:60] in seen: continue
        seen.add(h[:60]); print(f"  > {h}")
