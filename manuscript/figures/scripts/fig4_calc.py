"""Numbers for Fig. 4 from saved results only. Unit ratio -> data set mean -> median over data sets, as in scripts 181, 183 and e3_score."""
import csv, math, collections as C, numpy as np, os
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))); fl=lambda s: float(s) if s not in("","NA","NaN",None) else math.nan
rd=lambda p: list(csv.DictReader(open(f"{ROOT}/{p}")))
def dsmean(x):                                              # [(dataset,value)] -> {dataset: mean}
    g=C.defaultdict(list); [g[d].append(v) for d,v in x if math.isfinite(v)]; return {d:sum(v)/len(v) for d,v in sorted(g.items())}
med=lambda d: float(np.median(list(d.values()))) if d else math.nan
rt=lambda a,b: a/b if b>0 else math.nan
def compare(R,me,base,cs,ct):                               # paired with the default on the same cell types (and same splits)
    o={}
    for t in("chip","perturb"):
        B={(r["ds"],r["ct"]):r for r in R if r["me"]==base and r["truth"]==t}; M=[(r,B[r["ds"],r["ct"]]) for r in R if r["me"]==me and r["truth"]==t and (r["ds"],r["ct"]) in B]
        f=lambda g: dsmean([(r["ds"],g(r,b)) for r,b in M]); s=f(lambda r,b: rt(fl(r[cs]),fl(b[cs]))); k=f(lambda r,b: rt(fl(r[ct]),fl(b[ct]))); n=f(lambda r,b: fl(r["net"])-fl(b["net"]))
        v=[x for x in(med(s),med(k)) if math.isfinite(x)]; o[t]=dict(sig=med(s),top=med(k),ratio=sum(v)/len(v) if v else math.nan,nsig=len(s),ntop=len(k),dnet=med(n),nds=len(n))
    return o
R1=rd("results/truth/sc_dev1_all.csv"); RF=rd("results/truth/sc_final_all.csv"); RE=rd("exploratory/results/scores.csv"); RP=[r for r in rd("results/truth/sc_frames.csv") if r["test"]=="pb15"]
if __name__=="__main__":
    show=lambda n,o: print(f"{n:10s}",{t:{k:(round(v,3) if isinstance(v,float) else v) for k,v in o[t].items()} for t in o})
    for m in("leiden","ensW","ensL","rankL","stabL","disjL","disjW","voteW","voteL"): show(m,compare(R1,m,"single","D","D20"))
    for ax in("A","D","N75","N50","N25"):
        for m in("poolL","donW","donL","donC","donE","donLm"): show(ax+" "+m,compare([r for r in RF if r["axis"]==ax],m,"base","sig","top20"))
    show("pb15",compare(RP,"pb","base","sig","top20"))
    for t in("hs","hsL","hsH","cnmf"): show(t,compare([r for r in RE if r["test"]==t],t,"base","sig","top20"))
    for c in("C20","D20","D20n"): d=dsmean([(r["ds"],fl(r[c])) for r in R1 if r["me"]=="single" and r["truth"]=="chip"]); n=sum(math.isfinite(fl(r[c])) for r in R1 if r["me"]=="single" and r["truth"]=="chip"); print("round1",c,len(d),"ct",n,round(med(d),4))
    b=[r for r in RF if r["me"]=="base" and r["axis"]=="D" and r["truth"]=="chip"]; T=dsmean([(r["ds"],fl(r["top20"])) for r in b]); N=dsmean([(r["ds"],fl(r["top20n"])) for r in b]); K={d:(N[d]-T[d])/N[d] for d in T}; print("final",med(T),med(N),"kappa",med(K),len(K)); print({d:round(v,2) for d,v in K.items()})
