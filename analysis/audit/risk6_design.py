import re
from xml.etree import ElementTree as ET
t = re.sub(r'\s+',' '," ".join(x.strip() for x in ET.parse("ft/7248089.xml").getroot().itertext() if x and x.strip()))
print("PMC7248089 (Penn-Nicholson, RISK6) -- ACS design language\n")
for pat,lab in [(r'[^.]*\bmatch[^.]{0,300}\.', "MATCH"),
                (r'[^.]*\bbin\b[^.]{0,200}\.', "BIN"),
                (r'[^.]*adolescent cohort[^.]{0,260}\.', "ACS"),
                (r'[^.]*\b(?:46|107|\d+)\s+(?:progressors?|matched controls?)[^.]{0,200}\.', "N")]:
    seen=set()
    for m in re.finditer(pat, t, re.I):
        s=m.group(0).strip()
        if len(s)<50 or len(s)>340 or s[:60] in seen: continue
        seen.add(s[:60]); print(f"  [{lab}] {s}")
        if len(seen)>=3: break
    print()
