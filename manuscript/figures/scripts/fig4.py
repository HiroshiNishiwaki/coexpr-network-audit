import csv, math, numpy as np; from scipy.stats import wilcoxon; from figstyle import *; from fig4_calc import *; from matplotlib.patches import FancyBboxPatch, Rectangle
rng=np.random.default_rng(20261216); summ=[]
def ci(v,B=10000): v=np.asarray(v); return np.percentile(np.median(rng.choice(v,(B,len(v))),axis=1),[2.5,97.5])
def W(n,h,r):
    with open(f"{SRC}/{n}","w",newline="") as f: o=csv.writer(f); o.writerow(h); o.writerows(r)
def ratio(R,me,base,cs,ct,B=100000):                          # registered ratio for ChIP, with data sets resampled
    o=compare(R,me,base,cs,ct); D={(r["ds"],r["ct"]):r for r in R if r["me"]==base and r["truth"]=="chip"}; M=[(r,D[r["ds"],r["ct"]]) for r in R if r["me"]==me and r["truth"]=="chip" and (r["ds"],r["ct"]) in D]
    s=dsmean([(r["ds"],rt(fl(r[cs]),fl(b[cs]))) for r,b in M]); k=dsmean([(r["ds"],rt(fl(r[ct]),fl(b[ct]))) for r,b in M]); ds=sorted(set(s)|set(k)); A=np.array([[s.get(d,np.nan),k.get(d,np.nan)] for d in ds]); A=A[:,np.isfinite(A).any(0)]
    bs=np.nanmedian(A[rng.integers(0,len(ds),(B,len(ds)))],axis=1).mean(1); l,h=np.nanpercentile(bs,[2.5,97.5]); return o["chip"]["ratio"],l,h,o["chip"]["dnet"],o["perturb"]["dnet"],len(ds),o["chip"]["nsig"],o["chip"]["ntop"],[[d,*["" if d not in q else q[d] for q in(s,k)]] for d in ds]
H=212*MM; fig=plt.figure(figsize=(FULL,H)); ym=lambda mm: mm/212
# a
panel(fig,.01,ym(204),"a","Two ways to split the same cells"); a=fig.add_axes([.02,ym(160),.38,ym(42)]); a.set(xlim=(0,100),ylim=(0,100)); a.axis("off")
MK=["o","s","^","D"]; CL=["#D55E00","#F0A36B","#7F7F7F","#BDBDBD"]
def cells(x0,y0,ids,seed):
    r=np.random.default_rng(seed); a.add_patch(FancyBboxPatch((x0,y0),27,30,boxstyle="round,pad=0,rounding_size=2",fc=FILL,ec="none")); g=[(i,j) for j in range(3) for i in range(6)]; ids=list(ids); r.shuffle(ids)
    for (i,j),q in zip(g,ids): a.plot(x0+3.6+i*4,y0+6.5+j*8.5,MK[q],ms=3.2,color=CL[q],mew=0)
for y,t,A_,B_ in((60,"Cells at random",[0]*5+[1]*4+[2]*5+[3]*4,[0]*4+[1]*5+[2]*4+[3]*5),(22,"By donor",[0]*9+[1]*9,[2]*9+[3]*9)):
    a.text(0,y+15,t,va="center",fontsize=7,fontweight="bold"); cells(34,y,A_,1); cells(68,y,B_,2)
a.text(47.5,96,"Half 1",ha="center",va="center",fontsize=6.5); a.text(81.5,96,"Half 2",ha="center",va="center",fontsize=6.5)
for q in range(4): a.plot(34+q*16,8,MK[q],ms=3.6,color=CL[q],mew=0); a.text(36.5+q*16,8,f"Donor {q+1}",va="center",fontsize=6)
# b
panel(fig,.46,ym(204),"b","Splitting by donor replaces more top factors than splitting cells (hdWGCNA)"); b=fig.add_axes([.53,ym(170),.455,ym(28)]); grid(b); pb=[]
F=[r for r in RF if r["me"]=="base" and r["axis"]=="D" and r["truth"]=="chip"]
# Final comparison only (record 判定基準_最終条件の細胞分け, post hoc): cell splits from scripts/198, on the cell types that also have donor splits.
# The initial comparison (60.9 / 75.5 / 80.5%) moved to Supplementary Table 2. Intervals here use their own generator, seeded as in scripts/199,
# and the shared generator is advanced as before (5 intervals of 11 data sets) so that panels c-f are unchanged.
FU={(r["ds"],r["ct"]) for r in F if math.isfinite(fl(r["top20"]))}; CS=[r for f_ in sorted(__import__("glob").glob(f"{ROOT}/results/truth/sc_final_cells/*.csv")) for r in csv.DictReader(open(f_)) if r["me"]=="base" and r["axis"]=="C" and r["truth"]=="chip" and (r["ds"],r["ct"]) in FU]
rb=np.random.default_rng(20261216); cib=lambda v,B=10000: np.percentile(np.median(rb.choice(np.asarray(v),(B,len(v))),axis=1),[2.5,97.5])
G=[(0,"Cells split","top20",CS,0),(1,"Donors split","top20",F,0),(2,"Donors split, random\ntargets (chance level)","top20n",F,1)]
for x,t,c,R,n in G:
    d=dsmean([(r["ds"],100*fl(r[c])) for r in R]); u=sum(math.isfinite(fl(r[c])) for r in R); v=list(d.values()); m=np.median(v); l,h=cib(v); pb+=[["Final comparison",t.replace("\n"," "),k,z] for k,z in d.items()]; summ.append(["b","Final comparison: "+t.replace("\n"," "),len(v),u,m,l,h]); col="#8C8C8C" if n else SC
    b.plot(x-.2+np.random.default_rng(1).uniform(-.13,.13,len(v)),v,"o",ms=3,color=col,alpha=.55,mew=0); b.plot([x+.08]*2,[l,h],color=INK,lw=1); b.plot(x+.08,m,"D",ms=4.5,color=INK,mec="white",mew=.8,zorder=4); b.text(x+.17,m,f"{m:.1f}%",va="center",fontsize=6.5)
for _ in range(5): rng.choice(np.zeros(11),(10000,11))
b.set(xlim=(-.5,2.75),ylim=(0,108),yticks=[0,25,50,75,100],ylabel="Replaced (%)\n← more stable    less stable →"); b.set_xticks([g[0] for g in G],[g[1] for g in G]); b.tick_params(axis="x",labelsize=6,length=0)
b.text(1.02,-38,"11 data sets, 54 cell types, 3 splits of each kind",ha="center",va="top",fontsize=6)
# c
FD=[r for r in RF if r["axis"]=="D"]; ex=lambda t:[r for r in RE if r["test"]==t]; f1=lambda m:(R1,m,"single","D","D20"); f2=lambda m:(FD,m,"base","sig","top20"); f3=lambda m:(ex(m),m,"base","sig","top20")
S=[("Changes within hdWGCNA (14)",[("Leiden",f2("poolL")),("Consensus of resampled networks, tree",f1("ensW")),("Consensus of resampled networks, Leiden",f1("ensL")),("Rank correlation, Leiden",f1("rankL")),("Leiden, most reproducible resolution",f1("stabL")),("Non-overlapping metacells, tree",f1("disjW")),("Non-overlapping metacells, Leiden",f1("disjL")),("Majority of three β values, tree*",f1("voteW")),("Majority of three resolutions, Leiden*",f1("voteL")),("Within-donor metacells, tree",f2("donW")),("Within-donor metacells, Leiden",f2("donL")),("Within-donor, donor means removed, Leiden",f2("donC")),("Within-donor, consensus, Leiden",f2("donE")),("Within-donor, Leiden, matched module number",f2("donLm"))]),
 ("Other frameworks (5)",[("Pseudobulk WGCNA (4 data sets)",(RP,"pb","base","sig","top20")),("Hotspot",f3("hs")),("Hotspot + Leiden",f3("hsL")),("Hotspot + Harmony",f3("hsH")),("cNMF",f3("cnmf"))])]
EXP={"Hotspot + Leiden","Hotspot + Harmony","cNMF"}                 # exploratory: added after the 16 prespecified alternatives had failed (diamonds)
panel(fig,.01,ym(146),"c","19 alternatives: only Hotspot + Harmony met the threshold, narrowly"); c=fig.add_axes([.315,ym(57),.205,ym(82)]); grid(c,"x"); y=0; pc=[]; tc=[]; T=c.get_yaxis_transform()
c.axvline(1,color=INK2,lw=.8); c.axvline(.85,color=INK,lw=1,ls=(0,(3,1.5)))
for gi,(h,L) in enumerate(S):
    c.text(-1.42,y,h,transform=T,va="center",fontsize=6.5,fontweight="bold"); y+=1
    for n,r in sorted(((n,ratio(*q)) for n,q in L),key=lambda z:z[1][0]):
        m,l,u,dc,dp,nd,ns,nt,pt=r; col=HOTSPOT if n.startswith("Hotspot") else LEIDEN if n=="Leiden" else WGCNA; ok=m<=.85 and dc>=0 and dp>=0; c.plot([l,u],[y,y],color=col,lw=1); c.plot(m,y,"o",ms=4.8,color=col,mec="white",mew=.7,zorder=4)
        c.text(-1.38,y,n,transform=T,va="center",fontsize=6.3,fontweight="bold" if n=="Hotspot + Harmony" else "normal"); [c.text(x,y,s,transform=T,va="center",ha="right",fontsize=6.3,fontweight="bold" if ok and x<1.2 else "normal") for x,s in((1.2,f"{m:.3f}" if ok else f"{m:.2f}"),(1.43,f"{dc:+.1f}".replace("-","−")),(1.66,f"{dp:+.0f}".replace("-","−")))]
        tc.append([h,n,m,l,u,dc,dp,nd,ns,nt,"yes" if ok else "no"]); pc+=[[n,*z] for z in pt]; y+=1
    y+=.4
for x,s in((1.2,"Ratio"),(1.43,"ChIP"),(1.66,"Pert.")): c.text(x,-1.05,s,transform=T,va="center",ha="right",fontsize=6.3)
c.text(1.66,-1.95,"Net recovery,\nchange",transform=T,va="bottom",ha="right",fontsize=6.3,linespacing=1.1) if 0 else c.text(1.47,-2.0,"Change in recovery",transform=T,va="center",ha="center",fontsize=6.3)
c.text(.845,-1.0,"Threshold 0.85",va="center",ha="right",fontsize=6); c.text(-1.42,-.075,"* Majority of three β values or resolutions (≥2 of 3):\n   ratio for significant factors only (no ranking)",transform=c.transAxes,va="center",fontsize=5.8,color=INK2,linespacing=1.05); c.set(ylim=(y-.6,-.6),xlim=(.58,1.52),xticks=[.6,.8,1,1.2,1.4],xlabel="Ratio to hdWGCNA (below 1, more stable)"); c.set_yticks([]); c.spines["left"].set_visible(False)
# d
panel(fig,.695,ym(146),"d","Leiden relative to hdWGCNA, by what is varied"); d=fig.add_axes([.80,ym(104),.185,ym(35)]); grid(d,"x"); d.axvline(1,color=INK2,lw=.8); d.axvline(.85,color=INK,lw=1,ls=(0,(3,1.5))); pd_=[]
for i,(ax,n) in enumerate([("A","Settings"),("D","Donors"),("N75","75% of cells"),("N50","50% of cells"),("N25","25% of cells")]):
    m,l,u,dc,dp,nd,ns,nt,pt=ratio([r for r in RF if r["axis"]==ax],"poolL","base","sig","top20"); d.plot([l,u],[i,i],color=LEIDEN,lw=1); d.plot(m,i,"o",ms=4.8,color=LEIDEN,mec="white",mew=.7,zorder=4); d.text(2.28,i,f"{m:.2f}",ha="right",va="center",fontsize=6.3); pd_+=[[n,*z] for z in pt]; summ.append(["d",n,nd,"",m,l,u])
d.set(ylim=(4.5,-.75),xlim=(.45,2.3),xticks=[.5,1,1.5],xlabel="Ratio to hdWGCNA"); d.set_yticks(range(5),["Settings\n(β / resolution)","Donors","75% of cells","50% of cells","25% of cells"]); d.tick_params(axis="y",length=0)
# e
panel(fig,.695,ym(86),"e","Agreement beyond chance (hdWGCNA)"); e=fig.add_axes([.72,ym(57),.25,ym(22)]); grid(e,"x"); X=dsmean([(r["ds"],fl(r["top20"])) for r in F]); N=dsmean([(r["ds"],fl(r["top20n"])) for r in F]); K={k:(N[k]-X[k])/N[k] for k in X}; v=list(K.values()); m=np.median(v); l,u=ci(v); summ.append(["e","kappa, donors split",len(v),"",m,l,u])
e.plot(v,.25+np.random.default_rng(2).uniform(-.1,.1,len(v)),"o",ms=3.2,color=SC,alpha=.55,mew=0); e.plot([l,u],[.55]*2,color=INK,lw=1); e.plot(m,.55,"D",ms=4.5,color=INK,mec="white",mew=.8,zorder=4); e.text(m,.68,f"κ = {m:.2f} ({l:.2f}–{u:.2f})",ha="left",va="bottom",fontsize=6.5); e.axvline(0,color=INK2,lw=.8)
e.set(xlim=(-.06,1.02),ylim=(0,1),xticks=[0,.25,.5,.75,1],xlabel="Donor split, top 20 factors"); e.set_xticklabels(["0\nchance","0.25","0.5","0.75","1\nidentical"]); e.set_yticks([]); e.spines["left"].set_visible(False)
# f
panel(fig,.01,ym(40),"f","Factors surviving all three β values replicate no better than an equally short list (hdWGCNA)"); f=fig.add_axes([.075,ym(13.5),.905,ym(22.5)]); grid(f); CD=[r for r in rd("exploratory/results/core_datasets.csv") if r["sel"]=="chip" and r["test"]=="4 other patients"]; V={}; pf=[]
for i,(g,n) in enumerate([("survive","In top 20 at\nβ = 7, 9 and 11"),("topk","Matched count,\nlowest P (β = 9)"),("base","All top 20\n(β = 9)"),("drop","Dropped at\n≥1 β value"),("all","Chance\n(all factors)")]):
    D_={r["ds"]:100*fl(r["prec"]) for r in CD if r["grp"]==g and math.isfinite(fl(r["prec"]))}; V[g]=D_; v=list(D_.values()); m=np.median(v); l,u=ci(v); pf+=[[n.replace("\n"," "),k,z] for k,z in sorted(D_.items())]; summ.append(["f",n.replace("\n"," "),len(v),"",m,l,u])
    f.plot(i-.12+np.random.default_rng(1).uniform(-.09,.09,len(v)),v,"o",ms=3.2,color="#8C8C8C" if g=="all" else SC,alpha=.55,mew=0); f.plot([i+.08]*2,[l,u],color=INK,lw=1); f.plot(i+.08,m,"D",ms=4.5,color=INK,mec="white",mew=.8,zorder=4); f.text(i+.14,m,f"{m:.0f}%",va="center",fontsize=7)
def wp(x,y): q=np.array([x[k]-y[k] for k in x if k in y]); z=q[np.abs(q)>1e-12]; return np.median(q),wilcoxon(z).pvalue,len(q)
q=wp(V["survive"],V["topk"]); f.plot([0,0,1,1],[103,106,106,103],color=INK2,lw=.7); f.text(.5,108,f"P = {q[1]:.2f}",ha="center",va="bottom",fontsize=6.5); f.set(xlim=(-.4,4.6),ylim=(0,106),yticks=[0,25,50,75,100],ylabel="In top 20 of\nother donors (%)"); ks={g:np.median([fl(r["size"]) for r in CD if r["grp"]==g]) for g in ("survive","topk","base","drop","all")}; print("4f median list sizes",ks); f.set_xticks(range(5),[f"In top 20 at\nβ = 7, 9 and 11\n({ks['survive']:.1f} factors)",f"Matched count,\nlowest P (β = 9)\n({ks['topk']:.1f} factors)",f"All top 20\n(β = 9)\n({ks['base']:.1f} factors)",f"Dropped at\n≥1 β value\n({ks['drop']:.1f} factors)",f"Chance\n({ks['all']:.0f} testable\nfactors)"]); f.tick_params(axis="x",length=0)
for g in("topk","base","drop"): print("survive vs",g,wp(V["survive"],V[g]))
P_={g:{r["ds"]:fl(r["prec"]) for r in rd("exploratory/results/core_datasets.csv") if r["sel"]=="perturb" and r["test"]=="4 other patients" and r["grp"]==g} for g in("survive","topk")}; print("reverse direction, survive vs topk",wp(P_["survive"],P_["topk"]))
W("fig4b_points.csv",["comparison","condition","dataset","replaced_pct"],pb); W("fig4c_points.csv",["alternative","dataset","ratio_significant","ratio_top20"],pc); W("fig4c_summary.csv",["group","alternative","ratio","ci_low","ci_high","net_change_chip","net_change_perturb","n_datasets","n_significant","n_top20","meets_threshold"],tc)
W("fig4d_points.csv",["varied","dataset","ratio_significant","ratio_top20"],pd_); W("fig4e_points.csv",["dataset","kappa"],K.items()); W("fig4f_points.csv",["group","dataset","replicated_pct"],pf); W("fig4_summary.csv",["panel","condition","n_datasets","n_celltypes","median_or_ratio","ci_low","ci_high"],summ); save(fig,"Fig4")
for r in tc: print(*[round(x,3) if isinstance(x,float) else x for x in r[1:]],sep=" | ")
for r in summ: print(*[round(x,3) if isinstance(x,float) else x for x in r],sep=" | ")
