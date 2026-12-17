import sys, re, os, html
# Same field patterns as scripts/pmc_fields.py (the 145-paper audit), but prints EVERY matching
# sentence instead of the first three -- the tightened reading procedure used for papers 51-150.
# Adds the journal title. Usage: python3 -I scripts/pmc_fields_all.py <file.xml> ...
TAG = re.compile(r"<[^>]+>")
JRN = re.compile(r"<journal-title>(.*?)</journal-title>", re.S)
PAT = [
 ("POWER", re.compile(r"(soft[- ]?(?:threshold(?:ing)?)?\s*(?:power)?|softPower|power|β|beta)\s*(?:value\s*)?(?:was|of|=|:|set to|selected|chosen|estimated at)?\s*(\d{1,2})\b", re.I)),
 ("PST",   re.compile(r"pickSoftThreshold|pick\s*soft\s*threshold|scale[- ]free topology fit|sft|scale[- ]free fit index", re.I)),
 ("TYPE",  re.compile(r"\b(signed hybrid|unsigned|signed)\b", re.I)),
 ("MERGE", re.compile(r"(mergeCutHeight|merge\w*\s*(?:cut\s*)?height|cut\s*height|merging threshold|dissimilarity (?:of|threshold)|mergeCloseModules)", re.I)),
 ("MINSZ", re.compile(r"(minModuleSize|minimum module size|minimal module size|minimum size of modules|module size (?:was )?set)", re.I)),
 ("DEEP",  re.compile(r"deepSplit|deep split", re.I)),
 ("R2",    re.compile(r"R\s*\^?\s*2\s*[>=≥]\s*0?\.\d+|scale[- ]free .{0,40}0\.\d+", re.I)),
]
TRANS = str.maketrans({"‐":"-","‑":"-","‒":"-","–":"-","—":"-","−":"-"," ":" "})
for path in sys.argv[1:]:
    raw = open(path, encoding="utf-8", errors="replace").read()
    j = JRN.search(raw)
    jn = TAG.sub("", j.group(1)).strip() if j else "?"
    txt = re.sub(r"\s+", " ", html.unescape(TAG.sub(" ", raw)).translate(TRANS))
    sents = re.split(r"(?<=[.;])\s+", txt)
    print("@@@ %s | %s" % (os.path.basename(path).replace(".xml", ""), jn))
    wg = sum(1 for s in sents if re.search(r"WGCNA|weighted gene co", s, re.I))
    print("  [MENTIONS] WGCNA sentences: %d" % wg)
    for name, rx in PAT:
        hits = []
        for s in sents:
            if rx.search(s) and len(s) < 600:
                s = s.strip()
                if s not in hits: hits.append(s)
        for s in hits:
            print("  [%s] %s" % (name, s[:400]))
