#!/usr/bin/env python3
# Fetch known disease genes / drug targets from the public Open Targets Platform GraphQL API.
# Disease name strings and N=500 are frozen in
# results/check/判定基準_結論反転と既知遺伝子_計算前.md before any enrichment was computed.
# Usage: python3 -I scripts/ot_fetch.py <outdir>
import json, sys, time, urllib.request

API = "https://api.platform.opentargets.org/api/v4/graphql"
N = 500

NAMES = {
 "ACC":"adrenocortical carcinoma","BLCA":"bladder urothelial carcinoma","BRCA":"breast carcinoma",
 "CESC":"cervical squamous cell carcinoma","CHOL":"cholangiocarcinoma","COAD":"colon adenocarcinoma",
 "DLBC":"diffuse large B-cell lymphoma","ESCA":"esophageal carcinoma","GBM":"glioblastoma",
 "HNSC":"head and neck squamous cell carcinoma","KICH":"chromophobe renal cell carcinoma",
 "KIRC":"clear cell renal carcinoma","KIRP":"papillary renal cell carcinoma","LAML":"acute myeloid leukemia",
 "LGG":"low grade glioma","LIHC":"hepatocellular carcinoma","LUAD":"lung adenocarcinoma",
 "LUSC":"lung squamous cell carcinoma","MESO":"mesothelioma","OV":"ovarian carcinoma",
 "PAAD":"pancreatic adenocarcinoma","PCPG":"pheochromocytoma","PRAD":"prostate adenocarcinoma",
 "READ":"rectum adenocarcinoma","SARC":"sarcoma","SKCM":"cutaneous melanoma","STAD":"stomach adenocarcinoma",
 "TGCT":"testicular germ cell tumor","THCA":"thyroid carcinoma","THYM":"thymoma",
 "UCEC":"endometrial carcinoma","UCS":"uterine carcinosarcoma","UVM":"uveal melanoma",
 "GSE10846":"diffuse large B-cell lymphoma","GSE117973":"head and neck squamous cell carcinoma",
 "GSE20685":"breast carcinoma","GSE21653":"breast carcinoma","GSE2658":"multiple myeloma",
 "GSE30219":"non-small cell lung carcinoma","GSE32894":"bladder urothelial carcinoma",
 "GSE37642-GPL96":"acute myeloid leukemia","GSE39582":"colorectal carcinoma",
 "GSE41613":"head and neck squamous cell carcinoma","GSE44001":"cervical squamous cell carcinoma",
 "GSE65858":"head and neck squamous cell carcinoma","GSE68465":"lung adenocarcinoma",
 "GSE84437":"gastric carcinoma","GSE87211":"rectum adenocarcinoma","GSE205672":"sepsis",
}

def gql(q):
    req = urllib.request.Request(API, data=json.dumps({"query": q}).encode(),
          headers={"Content-Type": "application/json", "User-Agent": "research-script/1.0"})
    with urllib.request.urlopen(req, timeout=90) as r:
        return json.load(r)

def first_disease(name):
    q = '{ search(queryString:"%s", entityNames:["disease"]){ hits{ id name entity } } }' % name
    d = gql(q)["data"]["search"]["hits"]
    return (d[0]["id"], d[0]["name"]) if d else (None, None)

def targets(did, n):
    q = ('{ disease(efoId:"%s"){ associatedTargets(page:{index:0,size:%d}){ count '
         'rows{ score target{ approvedSymbol } } } } }') % (did, n)
    d = gql(q)["data"]["disease"]
    if d is None: return None
    rows = d["associatedTargets"]["rows"]
    return [(r["target"]["approvedSymbol"], r["score"]) for r in rows]

def main():
    out = sys.argv[1]
    man = []
    for co, nm in NAMES.items():
        try:
            did, dn = first_disease(nm)
            if did is None:
                man.append((co, nm, "", "", 0, "no disease hit")); continue
            tg = targets(did, N)
            if not tg:
                man.append((co, nm, did, dn, 0, "no targets")); continue
            with open("%s/%s.tsv" % (out, co), "w") as f:
                f.write("gene\tscore\n")
                for g, s in tg: f.write("%s\t%.6f\n" % (g, s))
            man.append((co, nm, did, dn, len(tg), ""))
            print(co, did, dn, len(tg), flush=True)
        except Exception as e:
            man.append((co, nm, "", "", 0, str(e)[:120])); print(co, "ERROR", e, flush=True)
        time.sleep(0.4)
    with open("%s/manifest.tsv" % out, "w") as f:
        f.write("cohort\tquery\tdisease_id\tdisease_name\tn_targets\tnote\n")
        for r in man: f.write("\t".join(str(x) for x in r) + "\n")
    print("done:", sum(1 for r in man if r[4] > 0), "of", len(man))

main()
