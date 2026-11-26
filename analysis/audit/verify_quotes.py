import re, os
from xml.etree import ElementTree as ET
def text_of(p):
    root = ET.parse(p).getroot()
    return re.sub(r'\s+',' '," ".join(x.strip() for x in root.itertext() if x and x.strip()))

def show(pid, pat, w=900):
    p=f"ft/{pid}.xml" if os.path.exists(f"ft/{pid}.xml") else f"ft/PMC{pid}.xml"
    t=text_of(p)
    print(f"\n{'='*100}\nPMC{pid}")
    for m in re.finditer(pat, t, re.I):
        print(f"\n  ...{t[max(0,m.start()-w):m.end()+w]}...")
        break

# the decisive sentence + surrounding methods context
show("7547102", r'each time point was considered as an independent sample')
# the correct-handling counterexamples
show("7066850", r'earliest time-point samples from the African cohort')
show("13733851", r'retained one baseline sample per participant')
