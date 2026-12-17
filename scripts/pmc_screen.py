import sys, re, os, html
TAG = re.compile(r"<[^>]+>")
TRANS = str.maketrans({"‐":"-","‑":"-","–":"-","—":"-","−":"-"," ":" "})
JRN = re.compile(r"<journal-title>(.*?)</journal-title>", re.S)
for p in sys.argv[1:]:
    raw = open(p, encoding="utf-8", errors="replace").read()
    j = JRN.search(raw); jn = TAG.sub("", j.group(1)).strip() if j else "?"
    txt = re.sub(r"\s+"," ", html.unescape(TAG.sub(" ", raw)).translate(TRANS))
    ty = len(re.findall(r"\b(unsigned|signed hybrid|networkType|TOMType)\b", txt, re.I))
    sg = len(re.findall(r"\bsigned\b", txt, re.I))
    pw = len(re.findall(r"(soft[- ]?threshold\w*\s*(power)?|softPower|power\s*\(?\s*(β|beta)|β\s*=)\s*(of|=|:|was|set to)?\s*\d{1,2}", txt, re.I))
    mg = len(re.findall(r"(mergeCutHeight|merge\w*\s*cut\s*height|MEDissThres|cut\s*height)", txt, re.I))
    sc = len(re.findall(r"single[- ]cell|scRNA|snRNA", txt, re.I))
    wg = len(re.findall(r"WGCNA|weighted gene co", txt, re.I))
    print("%s\t%s\tty=%d sg=%d pw=%d mg=%d sc=%d wg=%d" % (os.path.basename(p).replace(".xml",""), jn[:28], ty, sg, pw, mg, sc, wg))
