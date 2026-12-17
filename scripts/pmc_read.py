# Every sentence that could carry a WGCNA setting, for careful human reading. Paths as arguments.
import sys, re, os, html
TAG = re.compile(r"<[^>]+>")
K = re.compile(r"(soft[- ]?threshold|softPower|\bpower\b|β|beta|mergeCutHeight|cut\s*height|merg\w*\s*thresh|"
               r"minModuleSize|minimum module size|minClusterSize|deepSplit|networkType|signed|unsigned|"
               r"scale[- ]free|blockwiseModules|pickSoftThreshold|dissimilar)", re.I)
DROP = re.compile(r"\bG\s?\*\s?Power\b|statistical power|a priori power|power analysis|signed (?:informed )?consent|"
                  r"signed[- ]rank|powerful|empowered", re.I)
for path in sys.argv[1:]:
    raw = html.unescape(TAG.sub(" ", open(path,encoding="utf-8",errors="replace").read()))
    raw = raw.translate({0x2010:45,0x2011:45,0x2012:45,0x2013:45,0x2014:45,0x2212:45,0x00ad:45,
                         0x2018:39,0x2019:39,0x201c:34,0x201d:34,0x00a0:32})
    txt = re.sub(r"\s+"," ",raw)
    out, seen = [], set()
    for s in re.split(r"(?<=[.;])\s+", txt):
        for q in ([s] if len(s)<=400 else [s[i:i+400] for i in range(0,len(s),250)]):
            if K.search(q) and not DROP.search(q):
                k = re.sub(r"\W","",q)[:60]
                if k not in seen: seen.add(k); out.append(q.strip())
    print("@@@ " + os.path.basename(path).replace(".xml",""))
    for s in out: print("  | " + s[:300])
