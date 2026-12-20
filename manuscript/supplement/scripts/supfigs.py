"""Supplementary Figures 1-10, from saved results only. Usage: supfigs.py [numbers]"""
import sys,os,csv,math,collections as C,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); SUP=os.path.dirname(HERE); sys.path.insert(0,os.path.join(os.path.dirname(SUP),"figures","scripts"))
from figstyle import *; from figstyle import plt
from fig4_calc import rd,compare,dsmean,med,fl,R1,RF,RP,ROOT
from scipy.stats import spearmanr
fin=lambda x:[v for v in x if math.isfinite(v)]; M=lambda x: float(np.median(fin(x))) if fin(x) else math.nan
def out(n,head,rows):
    with open(f"{SUP}/source_data/{n}.csv","w",newline="") as f: csv.writer(f).writerows([head]+rows)
def save(fig,n):
    for e,k in(("pdf",{}),("svg",{}),("png",{"dpi":300})): fig.savefig(f"{SUP}/figures/{n}.{e}",facecolor="white",**k)
    plt.close(fig)
def F(h): return plt.figure(figsize=(FULL,h*MM))
def ax_(f,x,y,w,h,g="y"):
    a=f.add_axes([x,y,w,h]); grid(a,g)
    if g=="x": a.tick_params(axis="y",length=0)
    return a
def strip(a,y,v,c,horizontal=True,ms=3,seed=0,w=.16,mk="o"):
    v=np.array(fin(v)); j=np.random.default_rng(seed).uniform(-w,w,len(v)); (a.plot(v,y+j,mk,ms=ms,color=c,alpha=.5,mew=0) if horizontal else a.plot(y+j,v,mk,ms=ms,color=c,alpha=.5,mew=0))
def dia(a,x,y,c=INK): a.plot(x,y,"D",ms=4.6,color=c,mec="white",mew=.7,zorder=5)
def s1():
    T=rd("results/pmc_trend/type_reading_labels.csv"); A=rd("results/pmc_trend/all.csv"); B=rd("manuscript/figures/source_data/fig1b.csv"); per=lambda y:"2015-18" if y<=2018 else "2019-21" if y<=2021 else "2022-25"; P=["2015-18","2019-21","2022-25"]; n=C.Counter((r["period"],r["group"],r["label"]) for r in T); N=C.Counter(per(int(r["year"])) for r in A); au=C.Counter(per(int(r["year"])) for r in A if r["ty_rep"]=="TRUE")
    rows=[]
    for p,b in zip(P,B):
        a=au[p]*n[p,"auto","strict"]/20; e=float(b["reported_pct_strict"])/100*N[p]; rows.append([p,N[p],100*au[p]/N[p],float(b["reported_pct_strict"]),float(b["strict_low"]),float(b["strict_high"]),float(b["reported_pct_broad"]),float(b["broad_low"]),float(b["broad_high"]),100*n[p,"auto","strict"]/20,100*a/e])
    out("SupFig1a_b",["period","articles","uncorrected_pct","corrected_pct","low","high","corrected_any_type_pct","low_any","high_any","precision_pct","sensitivity_pct"],rows); print(*rows,sep="\n")
    f=F(62); lab=["2015–18","2019–21","2022–25"]; a=ax_(f,.065,.2,.2,.62); x=np.arange(3); panel(f,.01,.9,"a","Accuracy of the automated extractor")
    for k,(i,c,l,m) in enumerate(((9,BULK,"Precision","s"),(10,SC,"Sensitivity","o"))): a.plot(x,[r[i] for r in rows],m+"-",color=c,ms=5,lw=1.4); a.text(1,rows[1][i]+(-5 if k==0 else 5),l,ha="center",va="top" if k==0 else "bottom")
    a.set(ylim=(0,105),xlim=(-.3,2.3),xticks=x,ylabel="Accuracy (%)"); a.set_xticklabels(lab)
    b=ax_(f,.36,.2,.24,.62); panel(f,.305,.9,"b","Articles that state network type")
    for i,c,l,m,d in((2,INK2,"Extractor, uncorrected","s",-.13),(3,BULK,"Corrected: network type","o",0),(6,LEIDEN,"Corrected: any type","^",.13)):
        y=[r[i] for r in rows]; e=None if i==2 else [[r[i]-r[i+1] for r in rows],[r[i+2]-r[i] for r in rows]]; b.errorbar(x+d,y,yerr=e,fmt=m,color=c,ms=4.5,lw=1,label=l)
    b.set(ylim=(0,44),xlim=(-.4,2.4),xticks=x,ylabel="% of articles"); b.set_xticklabels(lab); b.legend(loc="upper right",handletextpad=.3,borderaxespad=0)
    Y=rd("results/pmc_trend/by_year.csv"); c=ax_(f,.7,.2,.285,.62); panel(f,.65,.9,"c","Settings named, by year (extractor, uncorrected)"); z=[int(r["year"]) for r in Y]
    for k,co,l,xy in(("mch",HOTSPOT,"mergeCutHeight",(2015.3,22.2)),("pst",LEIDEN,"pickSoftThreshold",(2020.2,20.3)),("type",INK2,"Network type",(2020.6,6.4))): c.plot(z,[float(r[k]) for r in Y],"o-",color=co,ms=3.2,lw=1.3); c.text(*xy,l)
    c.set(ylim=(0,26),ylabel="% of articles",xticks=[2015,2020,2025]); out("SupFig1c",["year","mergeCutHeight_pct","pickSoftThreshold_pct","network_type_pct"],[[r["year"],r["mch"],r["pst"],r["type"]] for r in Y]); save(f,"SupFig1")
def s2():
    def gmt(p,h=False): return [len({g.split(",")[0].upper() for g in l.rstrip("\n").split("\t")[2:] if g}) for l in open(f"{ROOT}/{p}") if l.split("\t")[0].strip() and (not h or " HUMAN " in l.split("\t")[0])]
    ch,pe=gmt("data/tftruth/chip.txt"),gmt("data/tftruth/perturb.txt",True); assert len(ch)==104 and len(pe)==952,(len(ch),len(pe)); f=F(66); rows=[]
    for k,(v,t,c) in enumerate(((ch,"ChIP-seq (104 sets)",BULK),(pe,"Perturbation (952 sets)",SC))):
        a=ax_(f,.065,.56-.37*k,.2,.28); b=np.geomspace(8,6000,22); a.hist(v,b,color=c,rwidth=.88); a.set_xscale("log"); a.set(xlim=(8,6000),ylabel="Sets"); a.text(.02,1.02,t,transform=a.transAxes,va="bottom",fontsize=6.5); a.tick_params(labelbottom=bool(k)); rows+=[[t.split(" (")[0],x] for x in v]
        if k: a.set_xlabel("Genes per set")
    panel(f,.01,.92,"a","Size of the target sets"); out("SupFig2a",["benchmark","genes"],rows)
    U=[r for r in rd("results/truth/units.csv") if r["mode"]=="set" and r["method"]=="wgcna"]; rows=[]
    for k,(tr,t) in enumerate((("chip","ChIP-seq"),("perturb","Perturbation"))):
        a=ax_(f,.375+.34*k,.19,.25,.63,"both"); hi=0
        for s,c,m,l in(("bulk",BULK,"o","Bulk"),("sc",SC,"^","Single-cell")):
            g=C.defaultdict(list); [g[r["ds"]].append((fl(r["hit"]),fl(r["hit"])-fl(r["net"]))) for r in U if r["truth"]==tr and r["src"]==s]; p=[[d,*np.nanmean(np.array(v),0)] for d,v in sorted(g.items())]; a.plot([q[2] for q in p],[q[1] for q in p],m,color=c,ms=3.8,alpha=.65,mew=0,label=f"{l} ({len(p)})"); hi=max([hi]+[max(q[1:]) for q in p]); rows+=[[tr,s,*q] for q in p]
        hi*=1.06; a.plot([0,hi],[0,hi],color=INK2,lw=.8,ls=(0,(3,1.5)),label="Equal (no gain)"); a.set(xlim=(-hi*.02,hi),ylim=(-hi*.02,hi),xlabel="Factors found, randomized targets",ylabel="Factors found, measured targets"); panel(f,.315+.34*k,.92,"bc"[k],f"{t}: found above chance"); a.legend(loc="lower right",handletextpad=.2)
    out("SupFig2b_c",["benchmark","source","dataset","found_measured","found_randomized"],rows); save(f,"SupFig2")
def s3():
    f=F(62); cmp=[("main","Type changed, matched power",SC,"D"),("same","Type changed, same power",HOTSPOT,"o"),("pow_m2","Same type, power −2",BULK,"v"),("pow_p2","Same type, power +2",BULK,"^")]; D={s:{r["cmp"]:r for r in rd(f"results/topjournal/{s}.csv")} for s in"ABCD"}; N={"A":28,"B":17,"C":32,"D":321}; rows=[]
    a=ax_(f,.07,.2,.42,.62); b=ax_(f,.57,.2,.17,.62); panel(f,.01,.9,"a","Agreement of modules with the authors' settings"); panel(f,.53,.9,"b","Top GO terms that remain")
    for i,s in enumerate("ABCD"):
        for k,(c,l,co,m) in enumerate(cmp): r=D[s][c]; x=i+(k-1.5)*.17; a.plot(x,fl(r["J"]),m,color=co,ms=5.5,label=l if i==0 else None); b.plot(x,100*int(r["kept"])/int(r["annotated"]),m,color=co,ms=4.6); rows.append([s,N[s],l,r["set"],r["J"],r["kept"],r["annotated"]])
    for y in(.5,.8): a.axhline(y,color=INK2,lw=.8,ls=(0,(3,1.5)))
    for y,t in((.9,"kept"),(.65,"mixed"),(.05,"different")): a.text(-.46,y,t,fontsize=6,color=INK2,style="italic",va="center")
    for q,yl in((a,"Module agreement (J)"),(b,"% of modules")): q.set_xticks(range(4)); q.set_xticklabels([f"Study {s}\nn = {N[s]}" for s in"ABCD"] if q is a else list("ABCD")); q.set_xlim(-.5,3.5); q.set_ylabel(yl)
    a.set_ylim(0,1); b.set_ylim(0,105); b.set_xlabel("Study"); f.legend(*a.get_legend_handles_labels(),loc="center left",bbox_to_anchor=(.77,.52),handletextpad=.3,labelspacing=1.1,fontsize=6); out("SupFig3",["study","samples","comparison","setting","J","terms_kept","modules_with_term"],rows); save(f,"SupFig3")
def s4():
    R=rd("results/truth/dev.csv"); T={"leiden":"Leiden","snn":"Shared neighbours","sub":"Resampled average","tomleiden":"Leiden on TOM","avgsub":"Powers and resamples averaged","substd":"Resampled, fixed scale","std":"Fixed scale","avg":"Average over powers","mr":"Mutual rank"}; g={}
    for s in("bulk","sc"):
        for m in["single"]+list(T): g[s,m]={v:dsmean([(r["ds"],fl(r[v])) for r in R if r["src"]==s and r["me"]==m and r["truth"]=="chip"]) for v in("A","B","net")}
    rows=[]
    for m in T:
        z=[m,T[m]]
        for v in("B","A"):
            for s in("bulk","sc"): x,y=g[s,m][v],g[s,"single"][v]; k=[d for d in x if d in y]; z.append(M([x[d] for d in k])/M([y[d] for d in k]))
        for s in("bulk","sc"): x,y=g[s,m]["net"],g[s,"single"]["net"]; z.append(M([x[d]-y[d] for d in x if d in y]))
        z.append("yes" if min(z[6:8])>=0 else "no"); rows.append(z)
    print(*[[q if isinstance(q,str) else round(q,2) for q in r] for r in rows],sep="\n"); out("SupFig4",["code","method","B_ratio_bulk","B_ratio_sc","A_ratio_bulk","A_ratio_sc","net_change_bulk","net_change_sc","no_loss_of_recovery"],rows)
    f=F(76); y=np.arange(len(rows))[::-1]
    for k,(i,t,xl,ref) in enumerate(((2,"Turnover, sample halves","Turnover ratio to WGCNA",1),(4,"Turnover, settings","Turnover ratio to WGCNA",1),(6,"Change in net recovery","Change in factors recovered",0))):
        a=ax_(f,.225+.262*k,.17,.225,.67,"x"); a.axvline(ref,color=INK2,lw=.8,ls=(0,(3,1.5))); a.plot([r[i] for r in rows],y+.12,"o",color=BULK,ms=5,label="Bulk (51)"); a.plot([r[i+1] for r in rows],y-.12,"^",color=SC,ms=5,label="Single-cell (10)"); a.set(ylim=(-.6,len(rows)-.4),xlabel=xl,yticks=y); a.set_yticklabels([r[1]+("" if r[8]=="yes" else " †") for r in rows] if k==0 else []); a.spines["left"].set_visible(False); panel(f,(.225+.262*k)-.02,.9,"abc"[k],t)
        if k==2: h=a.get_legend_handles_labels()
    f.legend(*h,loc="lower left",bbox_to_anchor=(.005,.0),handletextpad=.2); f.text(.225,.015,"† Excluded: fewer factors recovered in bulk or single-cell data.   Dashed lines, equal to WGCNA.",fontsize=6,color=INK2); save(f,"SupFig4")
def s6():
    T=[("voteL","Majority of three resolutions, Leiden*"),("disjL","Non-overlapping metacells, Leiden"),("leiden","Leiden"),("stabL","Leiden, reproducible resolution"),("rankL","Rank correlation, Leiden"),("disjW","Non-overlapping metacells, tree"),("ensL","Consensus, Leiden"),("voteW","Majority of three β values, tree*"),("ensW","Consensus, tree")]; rows=[]
    for m,l in T:
        z=[m,l]
        for c,t in(("D","D20"),("C","C20"),("A","A20")): z.append(compare(R1,m,"single",c,t)["chip"]["ratio"])
        for t in("D20","D20n"): z.append(med(dsmean([(r["ds"],fl(r[t])) for r in R1 if r["me"]==m and r["truth"]=="chip"])))
        rows.append(z)
    b=[med(dsmean([(r["ds"],fl(r[t])) for r in R1 if r["me"]=="single" and r["truth"]=="chip"])) for t in("D20","D20n")]; rows=rows+[["single","hdWGCNA (default)",1,1,1,*b]]; print(*[[q if isinstance(q,str) else round(q,3) for q in r] for r in rows],sep="\n"); out("SupFig6",["code","method","ratio_donor_halves","ratio_cell_halves","ratio_settings","top20_turnover_donor_halves","top20_turnover_randomized_targets"],rows)
    f=F(80); y=np.arange(len(rows))[::-1]
    for k,(i,t) in enumerate(((2,"Donor halves"),(3,"Cell halves"),(4,"Settings"))):
        a=ax_(f,.235+.172*k,.17,.15,.67,"x"); a.axvline(1,color=INK2,lw=.8,ls=(0,(3,1.5))); (a.axvline(.85,color=SC,lw=.9),a.text(.853,len(rows)-.45,"Threshold 0.85",color=SC,fontsize=5.8,va="bottom")) if k==0 else None; a.plot([r[i] for r in rows],y,"o",color=[SC,BULK,LEIDEN][k],ms=5); a.set(ylim=(-.6,len(rows)-.4),yticks=y,xlabel="Ratio to hdWGCNA",xlim=(.8,1.08) if k==0 else None); a.set_yticklabels([r[1] for r in rows] if k==0 else []); a.spines["left"].set_visible(False); panel(f,.215+.172*k,.9,"abc"[k],t)
    a=ax_(f,.77,.17,.215,.67,"x"); a.hlines(y,[100*r[5] for r in rows],[100*r[6] for r in rows],color=GRID,lw=2); a.plot([100*r[5] for r in rows],y,"o",color=SC,ms=5,label="Measured"); a.plot([100*r[6] for r in rows],y,"o",mfc="white",mec=INK2,ms=5,label="Randomized"); a.set(ylim=(-.6,len(rows)-.4),yticks=y,xlabel="Top-20 turnover, donor halves (%)"); a.set_yticklabels([]); a.spines["left"].set_visible(False); panel(f,.75,.9,"d","Against randomized targets"); f.legend(*a.get_legend_handles_labels(),loc="lower left",bbox_to_anchor=(.005,0),handletextpad=.2); f.text(.235,.015,"* Majority of three β values or resolutions: only the ratio for significant factors is defined.   Dashed lines, equal to hdWGCNA.",fontsize=6,color=INK2); save(f,"SupFig6")
def s5():
    E={"GTEx tissues":[r for r in rd("results/truth/equal_unseen.csv") if r["src"]=="bulk"],"Development cohorts":[r for r in rd("results/truth/equal_dev.csv") if r["src"]=="bulk"]}; ms=[("single","WGCNA",WGCNA),("leiden","Leiden",LEIDEN),("leidenM","Leiden, matched module number","#56B4E9")]; rows=[]; f=F(112); from scipy.stats import wilcoxon
    for j,(nm,R) in enumerate(E.items()):
        for k,(t,kk) in enumerate((("Measured targets",("B10","B20","B30")),("Randomized targets",("B20n",)))):
            a=ax_(f,[.075,.43][k],.6-.47*j,[.28,.11][k],.3); panel(f,[.02,.375][k],.94-.47*j,"abcdef"[3*j+k],f"{nm}: {t.lower()}" if k==0 else "Randomized targets")
            V={(m,q):{r["ds"]:100*fl(r[q]) for r in R if r["me"]==m and r["truth"]=="chip"} for m,_,_ in ms for q in kk}
            for i,q in enumerate(kk):
                for h,(m,l,c) in enumerate(ms):
                    v=fin(V[m,q].values()); x=i+(h-1)*.25; strip(a,x,v,c,False,2.2,seed=h,w=.06); a.plot([x-.1,x+.1],[M(v)]*2,color=INK,lw=1.6,zorder=4); o=[(V["single",q][d],V[m,q][d]) for d in V[m,q] if math.isfinite(V[m,q][d]) and math.isfinite(V["single",q].get(d,math.nan))]; w=math.nan if m=="single" else wilcoxon([s-e for s,e in o],zero_method="wilcox",correction=True,method="approx").pvalue; rows.append([nm,q,m,len(v),M(v),w])
            a.set(ylim=(0,100),xticks=range(len(kk)),xlim=(-.5,len(kk)-.5),ylabel="Turnover, sample halves (%)" if k==0 else ""); a.set_xticklabels([f"Top {q[1:3]}" for q in kk])
        a=ax_(f,.655,.6-.47*j,.33,.3); panel(f,.6,.94-.47*j,"cf"[j],f"{nm}: factors found in both halves"); 
        for h,(m,l,c) in enumerate(ms): v=[fl(r["common"]) for r in R if r["me"]==m and r["truth"]=="chip"]; strip(a,h,v,c,False,2.6,seed=h); a.plot([h-.25,h+.25],[M(v)]*2,color=INK,lw=1.6,zorder=4); rows.append([nm,"common",m,len(fin(v)),M(v),""])
        a.set(xticks=range(3),ylabel="Factors",xlim=(-.5,2.5)); a.set_ylim(0); a.set_xticklabels(["WGCNA","Leiden","Leiden,\nmatched"])
    f.legend([plt.Line2D([],[],marker="o",ls="",color=c,ms=4) for *_,c in ms],[l for _,l,_ in ms],loc="lower left",bbox_to_anchor=(.06,-.005),ncol=3,handletextpad=.2); print(*rows,sep="\n"); out("SupFig5",["data","measure","method","n","median","wilcoxon_p_vs_wgcna"],rows); save(f,"SupFig5")
def s7():
    m1=rd("exploratory/results/missing.csv"); m2=rd("exploratory/confirm/results/missing.csv"); T=[("hs","Hotspot"),("hsL","Hotspot + Leiden"),("hsH","Hotspot + Harmony"),("cnmf","cNMF")]; rows=[]
    for s,R in(("Development",m1),("Independent",m2)):
        for m,l in T:
            q=[r for r in R if r["me"]==m]
            if q: rows.append([s,l,sum(int(r["usable"]) for r in q),sum(int(r["base_ok"]) for r in q),sum(int(r["usable"])>0 for r in q),sum(int(r["base_ok"])>0 for r in q)])
    print(*rows,sep="\n"); out("SupFig7a",["data","method","usable_splits","splits_default_usable","celltypes_scored","celltypes_possible"],rows); f=F(66); y=np.arange(len(rows))[::-1]; a=ax_(f,.2,.17,.2,.66,"x"); v=[100*r[2]/r[3] for r in rows]; a.barh(y,v,.62,color=[HOTSPOT if r[0]=="Development" else BULK for r in rows]); a.set(xlim=(0,100),yticks=y,xlabel="Splits with modules in both halves (%)"); a.set_yticklabels([r[1]+(" (indep.)" if r[0]=="Independent" else "") for r in rows])
    for i,r in zip(y,rows): a.text(102,i,f"{r[2]}/{r[3]}",va="center",fontsize=6)
    a.spines["left"].set_visible(False); panel(f,.01,.91,"a","Splits that could be scored")
    P=rd("results/truth/sc_frames.csv"); rr=[]
    b=ax_(f,.535,.17,.17,.66); panel(f,.485,.91,"b","Pseudobulk, donors per half")
    for i,t in enumerate(("pb10","pb15")):
        q=[r for r in P if r["test"]==t]; B={(r["ds"],r["ct"]):r for r in q if r["me"]=="base" and r["truth"]=="chip"}; d=dsmean([(r["ds"],fl(r["top20"])/fl(B[r["ds"],r["ct"]]["top20"])) for r in q if r["me"]=="pb" and r["truth"]=="chip"]); e=dsmean([(r["ds"],fl(r["sig"])/fl(B[r["ds"],r["ct"]]["sig"]) if fl(B[r["ds"],r["ct"]]["sig"])>0 else math.nan) for r in q if r["me"]=="pb" and r["truth"]=="chip"]); x=compare(q,"pb","base","sig","top20")["chip"]; strip(b,i-.12,d.values(),BULK,False,4.5,w=.03); strip(b,i+.12,e.values(),SC,False,4.5,w=.03,mk="^"); b.plot([i-.28,i+.28],[x["ratio"]]*2,color=INK,lw=1.8); b.text(i,1.78,f"{x['ratio']:.2f}\n({x['nds']} data sets)",ha="center",va="top",fontsize=6); rr+=[[t,k,d.get(k,math.nan),e.get(k,math.nan),x["ratio"]] for k in d]
    b.axhline(.85,color=SC,lw=.9); b.axhline(1,color=INK2,lw=.8,ls=(0,(3,1.5))); b.set(xlim=(-.55,1.55),ylim=(0.4,1.8),xticks=[0,1],ylabel="Turnover ratio to hdWGCNA"); b.text(-.52,.86,"Threshold 0.85",color=SC,fontsize=5.8,ha="left",va="bottom"); b.set_xticklabels(["at least 10","at least 15\n(main)"]); print(*rr,sep="\n"); out("SupFig7b",["donors_per_half","dataset","ratio_top20","ratio_significant","mean_ratio_all"],rr)
    b.legend([plt.Line2D([],[],marker="o",ls="",color=BULK,ms=4),plt.Line2D([],[],marker="^",ls="",color=SC,ms=4)],["Top 20","Significant"],loc="lower center",ncol=2,handletextpad=.1,columnspacing=.8,borderaxespad=0)
    c=ax_(f,.79,.17,.195,.66,"x"); n={}; [n.setdefault(r["ds"],[]).append(int(r["ndon"])) for r in RF if r["me"]=="donW" and r["axis"]=="A" and r["truth"]=="chip"]; n=dict(sorted(n.items(),key=lambda z:M(z[1]))); ok={r["ds"] for r in RP}
    for i,(d,v) in enumerate(n.items()): strip(c,i,v,BULK if d in ok else INK2,True,3)
    c.set(yticks=range(len(n)),xlim=(0,26),xlabel="Donors with ≥50 cells"); c.set_yticklabels(list(n),fontsize=5.8); c.legend([plt.Line2D([],[],marker="o",ls="",color=BULK,ms=3.5),plt.Line2D([],[],marker="o",ls="",color=INK2,ms=3.5)],["Pseudobulk built","Not built"],loc="lower right",handletextpad=.1,borderaxespad=.2,fontsize=5.8); c.spines["left"].set_visible(False); panel(f,.735,.91,"c","Donors per cell type"); out("SupFig7c",["dataset","donors_with_50_cells","used_for_pseudobulk"],[[d,x,d in ok] for d,v in n.items() for x in v]); save(f,"SupFig7")
def s8():
    G=[("survive","Survived",LEIDEN),("topk","Same number,\nlowest P",HOTSPOT),("base","Full top 20",WGCNA),("drop","Lost",SC),("all","All tested","#999999")]; f=F(222); rows=[]; L="abcdefghijklmnop"
    for net,fn,nl in (("hdWGCNA","core_datasets.csv","hdWGCNA (β = 7, 9, 11)"),("Leiden","core_leiden_datasets.csv","Leiden (resolution 0.75, 1, 1.5)")):
      R=rd(f"exploratory/results/{fn}")
      for j0,(s,sn) in enumerate((("chip","ranked by ChIP-seq"),("perturb","ranked by perturbation"))):
        j=2*(net=="Leiden")+j0; yt=(.958,.728,.465,.235)[j]
        if j0==0: f.text(.01,yt+.012,nl,fontsize=7.4,fontweight="bold",va="bottom")
        for k,(t,tn) in enumerate((("4 other patients",""),("1 setting",""),("2 patient",""),("3 both",""))):
            a=ax_(f,.09+.237*k,yt-.175,.17,.13); tt={0:"Found again in other donors",1:"Survived settings:\nconfirmed by other benchmark",2:"Survived donor halves:\nconfirmed by other benchmark",3:"Survived both:\nconfirmed by other benchmark"}[k]; f.text(.055+.237*k,yt-.038,L[4*j+k],fontsize=8,fontweight="bold",va="bottom"); f.text(.075+.237*k,yt-.038,tt,va="bottom",fontsize=6.4,linespacing=1.15)
            for i,(g,l,c) in enumerate(G): v=[100*fl(r["prec"]) for r in R if r["sel"]==s and r["test"]==t and r["grp"]==g]; strip(a,i,v,c,False,2.4,seed=i); a.plot([i-.3,i+.3],[M(v)]*2,color=INK,lw=1.6,zorder=4); rows.append([net,s,t,g,len(fin(v)),M(v)])
            a.set(ylim=(0,100),xlim=(-.6,4.6),xticks=range(5),ylabel="Factors (%)" if k==0 else ""); a.set_xticklabels(["Survived","Matched","All top 20","Dropped","Chance"],rotation=45,ha="right",rotation_mode="anchor",fontsize=6)
        f.text(.006,yt-.11,sn[0].upper()+sn[1:],rotation=90,va="center",ha="left",fontsize=6.6,fontweight="bold")
    f.add_artist(plt.Line2D([.01,.99],[.492]*2,color="#BBBBBB",lw=.6,transform=f.transFigure))
    print(*rows,sep="\n"); out("SupFig8",["network","ranked_by","test","group","n_datasets","median_pct"],rows); save(f,"SupFig8")
def s10():
    V=[r for r in rd("results/truth/variance.csv") if math.isfinite(fl(r["sc2"]))]; K=C.defaultdict(list); [K[r["ds"]].append(r) for r in V]; D=sorted(K,key=lambda d:-np.median([fl(r["sc2"])/fl(r["sd2"]) if fl(r["sd2"])>0 else math.inf for r in K[d]])); f=F(78)
    for k,(q,t,xl,c) in enumerate((("sd2","Donor variance","σ$_d^2$ ($10^{-3}$)",BULK),("sc2","Cell variance","σ$_c^2$",SC))):
        a=ax_(f,.095+.24*k,.17,.2,.68,"x"); [strip(a,i,[fl(r[q])*(1000 if k==0 else 1) for r in K[d]],c,True,3.2) for i,d in enumerate(D)]; [dia(a,M([fl(r[q])*(1000 if k==0 else 1) for r in K[d]]),i) for i,d in enumerate(D)]; a.set(yticks=range(len(D)),xlabel=xl,ylim=(-.6,len(D)-.4)); a.set_yticklabels(D if k==0 else [],fontsize=6); a.spines["left"].set_visible(False); panel(f,[.01,.315][k],.91,"ab"[k],t); 
        if k==0: a.set_xlim(min(0,a.get_xlim()[0]))
    a=ax_(f,.6,.17,.15,.68); x=[fl(r["sc2"]) for r in V]; y=[fl(r["sc2_25"]) for r in V]; a.plot(x,y,"o",ms=3.4,color=SC,alpha=.6,mew=0); h=[min(x+y)*.97,max(x+y)*1.03]; a.plot(h,h,color=INK2,lw=.8,ls=(0,(3,1.5))); a.set(xlim=h,ylim=h,xlabel="σ$_c^2$ from 50 cells",ylabel="σ$_c^2$ from 25 cells"); rat=M([p/q for p,q in zip(y,x)]); a.text(.05,.96,f"ratio {rat:.2f}",transform=a.transAxes,va="top"); grid(a,"both"); panel(f,.555,.91,"c","σ$_c^2$ from 25 versus 50 cells")
    b=ax_(f,.835,.17,.15,.68); y=[fl(r["det"])*100 for r in V]; z=[fl(r["sc2"])/fl(r["sd2"]) if fl(r["sd2"])>0 else math.nan for r in V]; p=[(u,w) for u,w in zip(y,z) if math.isfinite(w)]; b.plot(*zip(*p),"o",ms=3.4,color=HOTSPOT,alpha=.6,mew=0); b.set_yscale("log"); b.set(xlabel="Mean % of cells\nexpressing a gene",ylabel="Equal point (cells per donor)"); rh=spearmanr(*zip(*p)).statistic; b.text(.05,.96,f"ρ = {rh:.2f}",transform=b.transAxes,va="top",bbox=dict(fc="white",ec="none",pad=.6)); panel(f,.785,.91,"d","Equal point and expression"); print(len(V),"ratio",rat,"rho",rh,"nonpositive sd2",sum(fl(r["sd2"])<=0 for r in V)); out("SupFig10",["dataset","celltype","donors","sd2","sc2","tau2","sd2_25","sc2_25","mean_fraction_expressing"],[[r[k] for k in("ds","ct","nd","sd2","sc2","tau2","sd2_25","sc2_25","det")] for r in V]); save(f,"SupFig10")
def s9():
    R=[r for r in rd("exploratory/confirm/results/scores.csv") if r["test"]=="hsH"]; tis={r["dataset"]:r["tissue"] for r in rd("manuscript/figures/source_data/fig5c.csv")}; g=lambda m,t:{(r["ds"],r["ct"]):r for r in R if r["me"]==m and r["truth"]==t}; f=F(118); rows=[]; O=sorted(tis); cc=lambda d:O.index(d)
    H,B=g("hsH","chip"),g("base","chip"); HP,BP=g("hsH","perturb"),g("base","perturb"); a=ax_(f,.23,.1,.29,.79,"x")
    for d in O:
        i=len(O)-1-cc(d); ks=[k for k in H if k[0]==d]; v=[fl(H[k]["top20"])/fl(B[k]["top20"]) if fl(B[k]["top20"])>0 else math.nan for k in ks]; a.plot(fin(v),[i]*len(fin(v)),"o",ms=4,color=HOTSPOT,alpha=.6,mew=0); dia(a,float(np.mean(fin(v))),i)
        rows+=[[d,tis[d],k[1],r,fl(H[k]["top20"]),fl(B[k]["top20"]),fl(H[k]["net"]),fl(B[k]["net"]),fl(HP[k]["net"]) if k in HP else math.nan,fl(BP[k]["net"]) if k in BP else math.nan,fl(H[k]["nmod"]),fl(B[k]["nmod"])] for k,r in zip(ks,v)]
    a.axvline(1,color=INK2,lw=.8,ls=(0,(3,1.5))); a.set(yticks=range(len(O)),ylim=(-.6,len(O)-.4),xlabel="Top-20 turnover ratio, Hotspot + Harmony / hdWGCNA"); a.set_yticklabels([tis[d][:1].upper()+tis[d][1:]+f" ({d})" for d in O[::-1]],fontsize=6); a.spines["left"].set_visible(False); panel(f,.01,.94,"a","Turnover ratio by cell type (dots) and data set (diamonds)"); a.text(1.02,len(O)-.5,"equal",fontsize=6,color=INK2,va="bottom"); assert len(rows)==58
    for k,(i,t,sc) in enumerate(((6,"Net recovery, ChIP-seq","symlog"),(8,"Net recovery, perturbation","symlog"),(10,"Number of modules","linear"))):
        b=ax_(f,[.62,.86,.62][k],[.6,.6,.1][k],.125 if k!=2 else .125,.29,"both"); x=[r[i+1] for r in rows]; y=[r[i] for r in rows]; b.plot(x,y,"o",ms=3,color=HOTSPOT,alpha=.55,mew=0); h=max(fin(x+y))*1.1; lo=min([0]+fin(x+y))*1.1; b.plot([lo,h],[lo,h],color=INK2,lw=.8,ls=(0,(3,1.5)))
        b.set(xlim=(lo-(0 if lo else h*.02),h),ylim=(lo-(0 if lo else h*.02),h),xlabel="hdWGCNA",ylabel="Hotspot + Harmony"); panel(f,[.565,.8,.565][k],[.94,.94,.44][k],"bcd"[k],["ChIP-seq recovery","Perturbation recovery",t][k]); up=sum(p>q for p,q in zip(y,x)); nn=sum(math.isfinite(p-q) for p,q in zip(y,x)); b.text(0,1.03,f"Hotspot + Harmony higher\nin {up} of {nn} cell types",transform=b.transAxes,va="bottom",fontsize=6,color=INK2); print(t,"higher",up,"of",sum(math.isfinite(p-q) for p,q in zip(y,x)))
    v=fin([r[3] for r in rows]); print("ratio>1 cell types",sum(q>1 for q in v),len(v)); out("SupFig9",["dataset","tissue","celltype","top20_ratio","top20_hsH","top20_wgcna","net_chip_hsH","net_chip_wgcna","net_perturb_hsH","net_perturb_wgcna","modules_hsH","modules_wgcna"],rows); save(f,"SupFig9")
for i in([int(x) for x in sys.argv[1:]] or range(1,11)): print("== S",i); globals()[f"s{i}"]()
