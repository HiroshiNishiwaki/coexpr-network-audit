import sys, re, os, html
TAG = re.compile(r"<[^>]+>")
TRANS = str.maketrans({"‐":"-","‑":"-","–":"-","—":"-","−":"-"," ":" "})
for path in sys.argv[1:]:
    raw = open(path, encoding="utf-8", errors="replace").read()
    txt = re.sub(r"\s+"," ", html.unescape(TAG.sub(" ", raw)).translate(TRANS))
    sents = re.split(r"(?<=[.;])\s+", txt)
    print("@@@ " + os.path.basename(path).replace(".xml",""))
    for i,s in enumerate(sents):
        if re.search(r"WGCNA|weighted gene co|co-?expression network|soft[- ]?threshold|coexpression module", s, re.I) and len(s)<600:
            print("   - " + s.strip()[:380])
