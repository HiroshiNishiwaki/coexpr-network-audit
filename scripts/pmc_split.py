# Split batched efetch XML into one file per article, named PMC<id>.xml, under <outroot>/<year>/
import sys, re, os
outroot = sys.argv[1]
for path in sys.argv[2:]:
    year = os.path.basename(os.path.dirname(path))
    od = os.path.join(outroot, year); os.makedirs(od, exist_ok=True)
    raw = open(path, encoding="utf-8", errors="replace").read()
    arts = re.findall(r"<article[ >].*?</article>", raw, re.S)
    for a in arts:
        m = re.search(r'<article-id[^>]*pub-id-type="pmc"[^>]*>(\d+)</article-id>', a)
        if not m:
            m = re.search(r'<article-id[^>]*pub-id-type="pmcid"[^>]*>PMC(\d+)</article-id>', a)
        if not m: continue
        with open(os.path.join(od, "PMC%s.xml" % m.group(1)), "w", encoding="utf-8") as f:
            f.write(a)
print("split done")
