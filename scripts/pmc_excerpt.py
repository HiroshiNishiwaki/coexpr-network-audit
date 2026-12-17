import sys, re, os, html
# Pull the WGCNA-relevant sentences out of a PMC full-text XML. Paths are given as arguments.
KEY = re.compile(r"(soft[- ]?threshold|softPower|soft power|power of|\bbeta\b|pickSoftThreshold|"
                 r"mergeCutHeight|merge\w* cut|minModuleSize|minimum module size|deepSplit|"
                 r"signed|unsigned|scale[- ]free|R\^?2|R2|TOM|blockwiseModules|WGCNA)", re.I)
TAG = re.compile(r"<[^>]+>")
for path in sys.argv[1:]:
    t = open(path, encoding="utf-8", errors="replace").read()
    body = t
    txt = html.unescape(TAG.sub(" ", body))
    txt = re.sub(r"\s+", " ", txt)
    sents = re.split(r"(?<=[.;])\s+", txt)
    hits = [s.strip() for s in sents if KEY.search(s) and len(s) < 700]
    seen = set(); out = []
    for s in hits:
        k = s[:80]
        if k in seen: continue
        seen.add(k); out.append(s)
    print("@@@ " + os.path.basename(path))
    for s in out[:14]:
        print("   - " + s[:420])
