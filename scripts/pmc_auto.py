# Automatic extraction of WGCNA settings from a PMC full-text XML. One value per field.
import sys, re, os, html, csv
TAG = re.compile(r"<[^>]+>")
POW = [
 re.compile(r"\b(?:β|beta|power)\s*=\s*(\d{1,2})(?![.,]\d)\b", re.I),
 re.compile(r"(?:soft[- ]?threshold\w*|soft)\s*(?:[- ]?threshold\w*)?\s*(?:power)?\s*\(?\s*(?:β|beta)?\s*\)?\s*(?:value)?\s*(?:is|are|was|were)?\s*(?:of|=|:|set to|selected as|selected|chosen|estimated at|applied|determined to be|determined as|as)\s*(\d{1,2})(?![.,]\d)\b", re.I),
 re.compile(r"(?:chose|choose|selected|set|used|applied)\s*(?:a\s*)?(\d{1,2})\s*(?:as\s*(?:the\s*)?)?(?:soft|power|β)", re.I),
 re.compile(r"\bpower\s*(?:value\s*)?(?:of|was)\s*(\d{1,2})(?![.,]\d)\b", re.I),
 re.compile(r"threshold\s*(?:power\s*)?(?:of|=|was)\s*(\d{1,2})(?![.,]\d)\b", re.I),
]
BAD = re.compile(r"\bG\s?\*\s?Power\b|\bGPower\b|statistical power|a priori power|power analysis|sample size|effect size", re.I)
MCH = [
 re.compile(r"mergeCutHeight\s*(?:of|=|:|was|threshold of)?\s*(0?\.\d+)", re.I),
 re.compile(r"(?:merg\w+|cut)\s*(?:module\s*)?(?:cut\s*)?height\s*(?:threshold\s*)?(?:of|=|:|was|at)?\s*(0?\.\d+)", re.I),
 re.compile(r"(?:merging|dissimilarity|MEDissThres)\s*(?:threshold)?\s*(?:of|=|:|was)?\s*(0?\.\d+)", re.I),
]
PST = re.compile(r"pickSoftThreshold|pick\s*soft\s*threshold|scale[- ]free topology (?:model )?fit|scale[- ]free (?:topology )?(?:fit )?(?:index|criterion)|scale[- ]free fit index", re.I)
TY  = re.compile(r"networkType\s*=\s*[\"“']?\s*(signed hybrid|signedHybrid|unsigned|signed)|\b(unsigned|signed hybrid)\s+(?:network|adjacency|correlation matrix)|\b(signed)\s+network\b", re.I)
w = csv.writer(sys.stdout); w.writerow(["pmcid","power","netype","mch","pst"])
for path in sys.argv[1:]:
    raw = html.unescape(TAG.sub(" ", open(path,encoding="utf-8",errors="replace").read()))
    raw = raw.translate({0x2010:45,0x2011:45,0x2012:45,0x2013:45,0x2014:45,0x2212:45,0x00ad:45,
                         0x2018:39,0x2019:39,0x201c:34,0x201d:34,0x00a0:32})
    txt = re.sub(r"\s+"," ",raw)
    parts = re.split(r"(?<=[.;])\s+", txt)
    sents = []
    for q in parts:
        if len(q) <= 600: sents.append(q)
        else:  # very long chunk: slide a window so the key clause is not lost
            for i in range(0, len(q), 300): sents.append(q[i:i+600])
    ctxp = [s for s in sents
            if re.search(r"(soft|\u03b2|beta|\bpower\b)", s, re.I)
            and re.search(r"(WGCNA|co-?expression|network|topolog|module|threshold|adjacency)", s, re.I)
            and not BAD.search(s)]
    ctx = [s for s in sents if re.search(r"(WGCNA|co-?expression|network|module|threshold|adjacency|cut\s*height|dissimilar)", s, re.I)]
    pw = "NA"
    for rx in POW:
        v = [m.group(1) for s in ctxp for m in [rx.search(s)] if m]
        if v: pw = v[0]; break
    mc = "NA"
    for rx in MCH:
        v = [m.group(1) for s in ctx for m in [rx.search(s)] if m]
        if v: mc = v[0]; break
    ty = "NR"
    for s in ctx:
        m = TY.search(s)
        if m:
            g = [x for x in m.groups() if x][0].lower()
            ty = "hybrid" if "hybrid" in g else g
            break
    # narrow, interpretable rule: does the paper name the pickSoftThreshold function?
    pst = 1 if re.search(r"pickSoftThreshold|pick\s*soft\s*threshold", txt, re.I) else 0
    w.writerow([os.path.basename(path).replace(".xml",""), pw, ty, mc, pst])
