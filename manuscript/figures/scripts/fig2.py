import csv, math, collections, numpy as np; from figstyle import *; from matplotlib.patches import FancyBboxPatch
ROOT=os.path.dirname(os.path.dirname(HERE)); rng=np.random.default_rng(20261216); KEY=["src","change","tom","link","cut"]
fl=lambda s: float(s) if s not in("","NA","NaN","nan") else math.nan
g=collections.defaultdict(list); cells=collections.defaultdict(set)
for r in csv.DictReader(open(f"{ROOT}/results/truth/ablation.csv")): g[tuple(r[k] for k in KEY)+(r["ds"],)].append([fl(r[k]) for k in("ARI","coph","rankTOM")]); cells[r["src"]].add((r["ds"],r["ct"]))
def mean(v): v=[x for x in v if math.isfinite(x)]; return sum(v)/len(v) if v else math.nan
D={k:[mean(c) for c in zip(*v)] for k,v in g.items()}                       # cell types averaged within a data set, as in 188b
def vals(metric,*k): return {q[-1]:v[metric] for q,v in D.items() if q[:-1]==k and math.isfinite(v[metric])}
ARI,COPH,RANK=0,1,2; pts={p:[] for p in "bcde"}; summ=[]
def draw(ax,p,row,x,metric,src,*k):
    d=vals(metric,src,*k); v=np.array([d[n] for n in sorted(d)]); m=np.median(v); b=np.median(rng.choice(v,(10000,len(v))),axis=1); l,h=np.percentile(b,[2.5,97.5]); col=BULK if src=="bulk" else SC
    pts[p]+=[[row,src,n,d[n]] for n in sorted(d)]; summ.append([p,row,src,len(v),m,l,h])
    j=np.random.default_rng(1).uniform(-.07,.07,len(v)); ax.plot(x-.06+j,v,"o",ms=2.4,color=col,alpha=.4,mew=0); ax.plot([x+.1]*2,[l,h],color=INK,lw=1); ax.plot(x+.1,m,"D",ms=4,color=INK,mec="white",mew=.7,zorder=4)
    ax.text(x+.155,m,f"{m:.2f}" if m<.99 or m==1 else f"{m:.3f}",va="center",fontsize=6.5); return m
def pair(ax,p,row,i,metric,*k): return [draw(ax,p,row,i+o,metric,s,*k) for s,o in(("bulk",-.27),("sc",.25))]
def base(ax,n,labels,yl): grid(ax); ax.set(xlim=(-.5,n-.38),ylim=(0,1.04),ylabel=yl,yticks=[0,.25,.5,.75,1]); ax.set_xticks(range(n),labels)
H=165*MM; fig=plt.figure(figsize=(FULL,H))
# a  schematic
a=fig.add_axes([.02,.715,.96,.225]); a.set(xlim=(0,100),ylim=(0,100)); a.axis("off"); panel(fig,.01,.955,"a","Where each setting enters the analysis")
S=[("Correlation","gene pairs"),("Adjacency","type and β applied"),("Topological overlap","shared neighbours"),("Tree","hierarchical clustering"),("Modules","tree cut at a height")]
w=15.5; xs=[11+i*18.3 for i in range(5)]
for i,(t,u) in enumerate(S):
    a.add_patch(FancyBboxPatch((xs[i],66),w,30,boxstyle="round,pad=0,rounding_size=1.2",fc="#E6F0F7" if i==1 else FILL,ec="none",mutation_aspect=4)); a.text(xs[i]+w/2,87,t,ha="center",va="center",fontsize=7,fontweight="bold"); a.text(xs[i]+w/2,74,u,ha="center",va="center",fontsize=6.5)
    if i: a.annotate("",(xs[i]-.2,81),(xs[i-1]+w+.2,81),arrowprops=dict(arrowstyle="-|>",lw=.7,color=INK2,mutation_scale=6,shrinkA=0,shrinkB=0))
ST={"g":("#DDF0E4","#1B6E3A"),"y":("#FCEBC7","#7A5200"),"r":("#F8D9D6","#9E2A1C"),"n":("#ECECEC","#595959")}
ROWS=((44,"Changing β",[("g","Order kept","values rescaled only"),("g","Order kept","ρ = 0.996, 0.98"),("y","Partly shifted","heights ρ = 0.87, 0.84"),("r","Cut shifts","fixed height: ARI 0.58, 0.39")]),
      (13,"Switching type",[("r","Reordered","negative correlations\nmove up"),("r","Reordered","ρ = 0.48, 0.40*"),("r","Reordered","heights ρ = 0.46, 0.32"),("r","Different modules","ARI 0.41, 0.42")]))
for y,t,c in ROWS:
    a.axhline(y+16,color=GRID,lw=.5); a.text(0,y,t,va="center",fontsize=7,fontweight="bold")
    for i,(k,lab,sub) in enumerate(c,start=1):
        fc,tc=ST[k]; a.add_patch(FancyBboxPatch((xs[i]+1,y+1.5),w-2,9,boxstyle="round,pad=0,rounding_size=1",fc=fc,ec="none",mutation_aspect=4))
        a.text(xs[i]+w/2,y+6,lab,ha="center",va="center",fontsize=6.8,fontweight="bold",color=tc); a.text(xs[i]+w/2,y-5,sub,ha="center",va="center",fontsize=6,color=INK2,linespacing=1.1)
Y1,Y2,HT=.405,.07,.225
# b
b=fig.add_axes([.075,Y1,.53,HT]); panel(fig,.01,Y1+HT+.025,"b","Module agreement after changing β, by way of cutting the tree"); base(b,3,["WGCNA default\n(fixed height)","WGCNA tree,\ncut into 30 groups","β cannot reorder tree,\nfixed height"],"Agreement (adjusted Rand index)")
for i,(n,k) in enumerate([("TOM, average linkage, fixed height (WGCNA default)",("beta","TOM","average","dyn")),("TOM, average linkage, 30 groups",("beta","TOM","average","k30")),("No TOM, complete linkage, fixed height",("beta","none","complete","dyn"))]): pair(b,"b",n,i,ARI,*k)
# c
c=fig.add_axes([.69,Y1,.295,HT]); panel(fig,.625,Y1+HT+.025,"c","Order of tree heights: β versus type"); base(c,2,["Changing β","Switching type"],"Rank correlation of tree heights")
for i,(n,w_) in enumerate([("Changing beta","beta"),("Switching type","type")]): pair(c,"c",n,i,COPH,w_,"TOM","average","dyn")
# d
d=fig.add_axes([.075,Y2,.53,HT]); panel(fig,.01,Y2+HT+.025,"d","A prediction that failed: complete linkage, changing β"); base(d,3,["Order of TOM values\n(Spearman ρ)","Order of tree heights\n(Spearman ρ)","Modules, fixed height\n(ARI)"],"Agreement (ρ or ARI)"); d.axvline(1.5,color=GRID,lw=.8,ls=(0,(3,2)))
for i,(n,m) in enumerate([("Rank correlation of TOM values",RANK),("Rank correlation of tree heights, complete linkage",COPH),("Adjusted Rand index, complete linkage, fixed height",ARI)]):
    pair(d,"d",n,i,m,"beta","TOM","complete","dyn")
    if i:
        for s,o in(("bulk",-.27),("sc",.25)): v=np.median(list(vals(m,s,"beta","TOM","average","dyn").values())); d.plot([i+o-.17,i+o+.14],[v,v],color=INK2,lw=1.1,ls=(0,(2,1.2)))
from matplotlib.lines import Line2D; d.legend([Line2D([0],[0],color=INK2,lw=1.1,ls=(0,(2,1.2)))],["Average linkage (WGCNA default)"],loc="lower right",bbox_to_anchor=(1.0,1.0),fontsize=6.5,handlelength=2.2,borderaxespad=0,borderpad=0)
# e
e=fig.add_axes([.69,Y2,.295,HT]); panel(fig,.625,Y2+HT+.025,"e","Leiden clustering, changing β"); base(e,2,["Correlation graph,\nadjacency weights","TOM graph,\nTOM weights"],"Agreement (adjusted Rand index)")
for i,(n,t) in enumerate([("Leiden, fixed neighbour graph, beta in edge weights","L_beta"),("Leiden, neighbour graph built from TOM","L_tom")]): pair(e,"e",n,i,ARI,"beta",t,"leiden","leiden")
# shared key
K=fig.add_axes([.25,.674,.5,.03]); K.set(xlim=(0,100),ylim=(0,1)); K.axis("off")
for x,s,t in((22,"bulk","Bulk (n = 51 cohorts)"),(62,"sc","Single-cell (n = 11 data sets)")): K.plot(x,.5,"o",ms=4,color=BULK if s=="bulk" else SC,mew=0); K.text(x+2,.5,t,va="center",fontsize=6.5)
def W(n,h,r):
    with open(f"{SRC}/{n}","w",newline="") as f: o=csv.writer(f); o.writerow(h); o.writerows(r)
for p in "bcde": W(f"fig2{p}_points.csv",["condition","source","dataset","value"],pts[p])
W("fig2_summary.csv",["panel","condition","source","n","median","ci_low","ci_high"],summ); save(fig,"Fig2")
print({s:(len(v),len({x[0] for x in v})) for s,v in cells.items()}); [print(*r[:4],*(round(x,3) for x in r[4:]),sep=" | ") for r in summ]
