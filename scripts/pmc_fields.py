import sys, re, os, html
TAG = re.compile(r"<[^>]+>")
PAT = [
 ("POWER", re.compile(r"(soft[- ]?(?:threshold(?:ing)?)?\s*(?:power)?|softPower|power|β|beta)\s*(?:value\s*)?(?:was|of|=|:|set to|selected|chosen|estimated at)?\s*(\d{1,2})\b", re.I)),
 ("PST",   re.compile(r"pickSoftThreshold|pick\s*soft\s*threshold|scale[- ]free topology fit|sft|scale[- ]free fit index", re.I)),
 ("TYPE",  re.compile(r"\b(signed hybrid|unsigned|signed)\b", re.I)),
 ("MERGE", re.compile(r"(mergeCutHeight|merge\w*\s*(?:cut\s*)?height|cut\s*height|merging threshold|dissimilarity (?:of|threshold)|mergeCloseModules)", re.I)),
 ("MINSZ", re.compile(r"(minModuleSize|minimum module size|minimal module size|minimum size of modules|module size (?:was )?set)", re.I)),
 ("DEEP",  re.compile(r"deepSplit|deep split", re.I)),
 ("R2",    re.compile(r"R\s*\^?\s*2\s*[>=≥]\s*0?\.\d+|scale[- ]free .{0,40}0\.\d+", re.I)),
 ("N",     re.compile(r"\b(\d{2,5})\s+(?:samples|patients|subjects|tumou?r samples|cases)\b", re.I)),
]
for path in sys.argv[1:]:
    txt = re.sub(r"\s+"," ",html.unescape(TAG.sub(" ", open(path,encoding="utf-8",errors="replace").read())))
    sents = re.split(r"(?<=[.;])\s+", txt)
    print("@@@ " + os.path.basename(path).replace(".xml",""))
    for name, rx in PAT:
        hits = []
        for s in sents:
            if rx.search(s) and len(s) < 500:
                s = s.strip()
                if s not in hits: hits.append(s)
        for s in hits[:3]:
            print("  [%s] %s" % (name, s[:300]))
