import csv, math, numpy as np; from scipy.stats import wilcoxon; from figstyle import *; from matplotlib.patches import FancyBboxPatch
ROOT=os.path.dirname(os.path.dirname(HERE)); fl=lambda s: float(s) if s not in("","NA","NaN") else math.nan
T={w:{(r["truth"],r["ds"],r["me"]):r for r in csv.DictReader(open(f"{ROOT}/results/truth/equal_{w}.csv")) if r["src"]=="bulk"} for w in("unseen","dev")}
def pairs(w,t,m):
    o=[(d,fl(T[w][t,d,"single"][m]),fl(T[w][t,d,"leidenM"][m])) for d in sorted({k[1] for k in T[w] if k[0]==t})]; return [x for x in o if math.isfinite(x[1]) and math.isfinite(x[2])]
rng=np.random.default_rng(20261216); pts={p:[] for p in "bcd"}; summ=[]
P=lambda p: f"P = {p:.3f}" if p<.1 else f"P = {p:.2f}"
def stat(p,w,t,m,label):
    q=pairs(w,t,m); s=np.array([x[1] for x in q]); l=np.array([x[2] for x in q]); d=l-s; b=np.percentile(np.median(rng.choice(d,(10000,len(d))),axis=1),[2.5,97.5]); pv=wilcoxon(d,correction=True,method="approx").pvalue
    pts[p]+=[[label,*x,x[2]-x[1]] for x in q]; summ.append([p,label,len(d),np.median(s),np.median(l),np.median(d),*b,pv,int((d>0).sum()),int((d<0).sum())]); return s,l,d,b,pv
H=128*MM; fig=plt.figure(figsize=(FULL,H))
a=fig.add_axes([.02,.56,.45,.37]); a.set(xlim=(0,100),ylim=(0,100)); a.axis("off"); panel(fig,.01,.95,"a","Study design")
for y,h,t,u,c in((74,24,"1. Pick one alternative","51 bulk cohorts (+10 single-cell sets): 9 methods vs WGCNA\n→ Leiden (correlation graph) selected (Supplementary Fig. 4)",FILL),(38,24,"2. Test once on unseen data","20 held-out GTEx tissues, Leiden unmatched\n(results in text; Supplementary Table 2, A5)","#E6F0F7"),(2,24,"3. Match module counts (panels b–d)","Leiden tuned to give about as many modules as WGCNA\n(GTEx tissues in b and d; development cohorts in c)",FILL)):
    a.add_patch(FancyBboxPatch((6,y),84,h,boxstyle="round,pad=0,rounding_size=2",fc=c,ec="none")); two="\n" in u; a.text(48,y+h-(5.5 if two else 8),t,ha="center",va="center",fontsize=7,fontweight="bold"); a.text(48,y+(9 if two else 8.5),u,ha="center",va="center",fontsize=6.5,linespacing=1.25)
for y in(74,38): a.annotate("",(48,y-11),(48,y-.8),arrowprops=dict(arrowstyle="-|>",lw=.7,color=INK2,mutation_scale=6,shrinkA=0,shrinkB=0))
def diff(p,w,x0,y0,title,px,py):
    panel(fig,px,py,p,title)
    for j,(t,lab,yl,tk) in enumerate([("chip","ChIP-seq",(-46,34),[-40,-20,0,20]),("perturb","Perturbation",(-460,340),[-400,-200,0,200])]):
        s,l,d,b,pv=stat(p,w,t,"net",lab); ax=fig.add_axes([x0+j*.225,y0,.165,.31]); grid(ax); ax.axhline(0,color=INK2,lw=.8)
        ax.plot(-.1+np.random.default_rng(1).uniform(-.16,.16,len(d)),d,"o",ms=3.2,color=LEIDEN,alpha=.5,mew=0); ax.plot([.2]*2,b,color=INK,lw=1); m=np.median(d); ax.plot(.2,m,"D",ms=4.5,color=INK,mec="white",mew=.8,zorder=4); ax.text(.27,max(m,yl[1]*.11),f"{m:+.1f}" if t=="chip" else f"{m:+.0f}",va="center",fontsize=7)
        ax.text(.02,.985,P(pv),transform=ax.transAxes,va="top",fontsize=6.5); ax.set(xlim=(-.4,.55),ylim=yl,yticks=tk); ax.set_xticks([0.05],[f"{lab}\nn = {len(d)}"]); ax.tick_params(axis="x",length=0)
        if j==0: ax.set_ylabel("Net recovery, Leiden − WGCNA\n(target sets beyond chance)")
diff("b","unseen",.585,.60,"GTEx tissues: Leiden recovered more targets",.49,.95)
diff("c","dev",.095,.10,"Development cohorts: no significant difference",.01,.455)
panel(fig,.49,.455,"d","GTEx tissues: no clear gain in stability")
for j,(m,lab) in enumerate([("B20","Measured targets"),("B20n","Randomized targets")]):
    s,l,d,b,pv=stat("d","unseen","chip",m,lab); ax=fig.add_axes([.585+j*.225,.10,.165,.31]); grid(ax); ax.plot([0,1],[100*s,100*l],color=GRID if 0 else "#BDBDBD",lw=.6,zorder=1)
    for x,v,c in((0,s,WGCNA),(1,l,LEIDEN)): ax.plot([x]*len(v),100*v,"o",ms=3,color=c,alpha=.6,mew=0,zorder=2)
    for x,v,o,h in((0,s,-.14,"right"),(1,l,.14,"left")): k=100*np.median(v); ax.plot(x+o,k,"D",ms=4.5,color=INK,mec="white",mew=.8,zorder=4); ax.text(x+o*1.7,k,f"{k:.0f}%",ha=h,va="center",fontsize=7)
    ax.text(.02,.985,P(pv),transform=ax.transAxes,va="top",fontsize=6.5); ax.set(xlim=(-.75,1.75),ylim=(0,108),yticks=[0,25,50,75,100]); ax.set_xticks([0,1],["WGCNA","Leiden"]); ax.text(.5,-.145,f"{lab}\nn = {len(s)}",transform=ax.transAxes,ha="center",va="top",fontsize=6.5)
    if j==0: ax.set_ylabel("Top 20 factors replaced (%)\n← more stable    less stable →",linespacing=1.4)
def W(n,h,r):
    with open(f"{SRC}/{n}","w",newline="") as f: o=csv.writer(f); o.writerow(h); o.writerows(r)
for p in "bcd": W(f"fig3{p}_points.csv",["benchmark","dataset","wgcna","leiden_matched","difference"],pts[p])
W("fig3_summary.csv",["panel","benchmark","n","median_wgcna","median_leiden","median_difference","ci_low","ci_high","wilcoxon_p","n_higher","n_lower"],summ); save(fig,"Fig3"); [print(*[round(x,3) if isinstance(x,float) else x for x in r]) for r in summ]
