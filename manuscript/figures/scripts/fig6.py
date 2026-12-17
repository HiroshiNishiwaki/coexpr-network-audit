import csv, math, collections, numpy as np; from scipy.stats import spearmanr; from figstyle import *; from matplotlib.patches import FancyBboxPatch, Circle
mpl.rcParams.update({"mathtext.fontset":"custom","mathtext.rm":"Liberation Sans","mathtext.it":"Liberation Sans:italic","mathtext.bf":"Liberation Sans:bold","mathtext.cal":"Liberation Sans:italic"})
ROOT=os.path.dirname(os.path.dirname(HERE)); fl=lambda s: float(s) if s not in("","NA","NaN") else math.nan
def W(n,h,r):
    with open(f"{SRC}/{n}","w",newline="") as f: o=csv.writer(f); o.writerow(h); o.writerows(r)
R=[{k:(r[k] if k in("ds","ct") else fl(r[k])) for k in r} for r in csv.DictReader(open(f"{ROOT}/results/truth/variance.csv"))]; K=[r for r in R if math.isfinite(r["sd2"])]; assert all(r["sd2"]>0 and r["tau2"]>0 for r in K)
DS=sorted({r["ds"] for r in K}); print(len(R),"units,",len(K),"usable,",len(DS),"data sets")
def by(f): return {d:float(np.median([f(r) for r in K if r["ds"]==d])) for d in DS}      # cell types -> data set median, as in script 189
icc=lambda M:(lambda r:r["sd2"]/(r["sd2"]+r["sc2"]/M)); n80=lambda M:(lambda r:4*(r["sd2"]+r["sc2"]/M)/r["tau2"]); mop=lambda q:(lambda r:math.sqrt(q*r["sc2"]/r["sd2"])); eq=by(lambda r:r["sc2"]/r["sd2"])
med=lambda d: float(np.median(list(d.values()))); summ=[["cells per donor at which donor and cell terms are equal","",med(eq),min(eq.values()),max(eq.values())]]
H=178*MM; fig=plt.figure(figsize=(FULL,H)); ym=lambda mm: mm/178; TH=dict(color=SC,lw=.7,alpha=.45); BK=dict(color=INK,lw=1.6)
def curves(ax,g,f,n,x,lab):
    Y=np.array([[by(f(v))[d] for v in x] for d in DS]); ax.plot(x,Y.T,**TH); ax.plot(x,np.median(Y,axis=0),**BK); W(n,["dataset",*[f"{lab}_{v:.0f}" for v in x]],[[d,*y] for d,y in zip(DS,Y)]); return Y
def mark(ax,f,pts,what,fmt,off):
    for v in pts: d=by(f(v)); m=med(d); ax.plot(v,m,"D",ms=4.5,color=INK,mec="white",mew=.8,zorder=5); ax.annotate(fmt(m),(v,m),xytext=off,textcoords="offset points",fontsize=7,ha="left" if off[0]>0 else "right",va="center",zorder=6,bbox=dict(fc="white",ec="none",pad=.6,alpha=.85)); summ.append([what,v,m,min(d.values()),max(d.values())])
# a
panel(fig,.01,ym(170),"a","Two sources of noise in a gene–gene correlation"); a=fig.add_axes([.02,ym(120),.46,ym(47)]); a.set(xlim=(0,100),ylim=(0,57)); a.set_aspect("equal",adjustable="box",anchor="W"); a.axis("off")
a.text(50,50,r"$V = \dfrac{\sigma_d^2}{N} + \dfrac{\sigma_c^2}{N\,M}$",ha="center",va="center",fontsize=12)
for i in range(4):
    r=np.random.default_rng(i); x=13+i*24.5; a.add_patch(Circle((x,24),9,fc="#FBEBDD",ec=SC,lw=.8)); p=[]
    while len(p)<11:
        q=r.uniform(-7,7,2)
        if np.hypot(*q)<7 and all(np.hypot(*(q-z))>2.6 for z in p): p.append(q)
    for q in p: a.plot(x+q[0],24+q[1],"o",ms=2.4,color=SC,mew=0)
    a.text(x,11.5,f"Donor {i+1}" if i<3 else "Donor N",ha="center",va="center",fontsize=6.5)
a.text(50,3.5,"Donor term: falls only with more donors (N)\nCell term: falls with more donors or more cells per donor (M)",ha="center",va="center",fontsize=6.5,linespacing=1.35)
# b
panel(fig,.50,ym(170),"b","No single number of cells per donor fits all data sets"); b=fig.add_axes([.60,ym(138),.385,ym(28)]); grid(b); x=np.logspace(math.log10(30),5,60); m=med(eq); dom={M:sum(v>M for v in eq.values()) for M in(100,500,1000)}; share=lambda M:(lambda r:100*M/(M+eq[r["ds"]]))     # one equal point per data set drives both rows of b
b.axvspan(100,1000,color="#E6F0F7",lw=0,zorder=0); curves(b,"b",share,"fig6b_curves.csv",x,"donor_share_pct_cells"); b.axhline(50,color=INK2,lw=.8,ls=(0,(3,1.5)))
mark(b,share,[100,500,1000],"donor share of noise (%)",lambda m:f"{m:.0f}%",(-6,7)); b.plot(m,50,"o",ms=5,color="white",mec=INK,mew=1.1,zorder=5)
b.text(316,103,"100–1,000 cells",ha="center",va="bottom",fontsize=6); b.text(9.4e4,45,"cell noise larger",ha="right",va="top",fontsize=6); b.text(34,55,"donor noise larger",ha="left",va="bottom",fontsize=6)
b.set(xscale="log",xlim=(30,1e5),ylim=(0,101),yticks=[0,25,50,75,100],ylabel="Donor share\nof noise (%)"); b.set_xticks([100,1000,10000]); b.minorticks_off(); b.tick_params(axis="x",labelbottom=False); fm=mpl.ticker.FuncFormatter(lambda v,_:f"{v:,.0f}")
b2=fig.add_axes([.60,ym(123),.385,ym(12)]); b2.axvspan(100,1000,color="#E6F0F7",lw=0,zorder=0); grid(b2,"x"); ev=sorted(eq.values()); b2.plot(ev,[.32+.16*(q%2) for q in range(len(ev))],"o",ms=4.6,color=SC,alpha=.75,mew=0,zorder=3); b2.plot([m,m],[.1,.7],color=INK,lw=1.2,zorder=4); b2.text(m,.74,f"median ~{round(m,-2):,.0f}",ha="center",va="bottom",fontsize=6.5)
b2.text(ev[0]*.82,.32,f"{ev[0]:,.0f}",ha="right",va="center",fontsize=6.5); b2.text(ev[-1]*1.22,.32+.16*((len(ev)-1)%2),f"~{round(ev[-1],-3):,.0f}",ha="left",va="center",fontsize=6.5)
b2.set(xscale="log",xlim=(30,1e5),ylim=(0,1.08),xlabel="Cells per donor"); b2.set_yticks([.4],["Equal point,\neach data set"]); b2.tick_params(axis="y",length=0,labelsize=6); b2.xaxis.set_major_formatter(fm); b2.set_xticks([100,1000,10000]); b2.minorticks_off(); b2.text(-.235,-1.08,f"Cell noise larger in {dom[100]}, {dom[500]} and {dom[1000]} of {len(DS)} data sets at 100, 500 and 1,000 cells",transform=b2.transAxes,ha="left",va="center",fontsize=6.5); summ+=[["data sets in which cell noise exceeds donor noise",M,v,"",len(DS)] for M,v in dom.items()]
# c
panel(fig,.01,ym(101),"c","Donors needed"); c=fig.add_axes([.075,ym(51),.235,ym(44)]); grid(c); x=np.logspace(math.log10(50),4,50); curves(c,"c",n80,"fig6c_curves.csv",x,"donors_needed_cells"); mark(c,n80,[100,500,1000],"donors needed for reproducibility 0.8",lambda m:f"{m:.0f}",(6,6)); c.set(xscale="log",yscale="log",ylim=(1,1.5e4),xlim=(50,1e4),xlabel="Cells per donor",ylabel="Donors for reproducibility 0.8"); c.xaxis.set_major_formatter(fm); c.yaxis.set_major_formatter(fm); c.minorticks_off()
# d
panel(fig,.345,ym(101),"d","Cost-optimal cells per donor"); d=fig.add_axes([.415,ym(51),.235,ym(44)]); grid(d); x=np.logspace(1.5,4.5,40); curves(d,"d",mop,"fig6d_curves.csv",x,"optimal_cells_cost_ratio"); mark(d,mop,[100,1000,10000],"optimal cells per donor",lambda m:f"{round(m/10)*10:,.0f}",(-5,7)); d.set(xscale="log",yscale="log",xlim=(31,32000),xlabel="Cost of one donor / cost of one cell",ylabel="Cells per donor"); d.set_xticks([100,1000,10000]); d.xaxis.set_major_formatter(fm); d.yaxis.set_major_formatter(fm); d.minorticks_off()
d.text(.97,.05,r"$M^{*} = \sqrt{\dfrac{c_d}{c_c}\,\dfrac{\sigma_c^2}{\sigma_d^2}}$",transform=d.transAxes,ha="right",va="bottom",fontsize=7.5,bbox=dict(fc="white",ec="none",pad=1))
# e
panel(fig,.69,ym(101),"e","Check in held-out donors"); e=fig.add_axes([.75,ym(51),.235,ym(44)]); V=[r for r in K if math.isfinite(r["pred"])]; p=np.array([1e3*r["pred"] for r in V]); o=np.array([1e3*r["obs"] for r in V]); rat=np.median(p/o); rho=spearmanr(p,o)[0]; grid(e); e.grid(axis="x",color=GRID,lw=.5); lim=(3,14.5); assert min(p.min(),o.min())>lim[0] and max(p.max(),o.max())<lim[1]
e.plot(lim,lim,color=INK2,lw=.8,ls=(0,(3,1.5))); e.plot(p,o,"o",ms=3.6,color=SC,alpha=.6,mew=0); e.text(.05,.96,f"Predicted / observed = {rat:.2f}\nRank correlation = {rho:.2f}\nn = {len(V)} cell types",transform=e.transAxes,va="top",fontsize=6.3,linespacing=1.3,bbox=dict(fc="white",ec="none",pad=.8,alpha=.9)); e.set(xlim=lim,ylim=lim,xticks=[4,8,12],yticks=[4,8,12],xlabel="Predicted variance ($10^{-3}$)",ylabel="Observed variance ($10^{-3}$)"); summ+=[["median predicted/observed",len(V),rat,(p/o).min(),(p/o).max()],["Spearman predicted vs observed",len(V),rho,"",""]]
W("fig6e_points.csv",["dataset","cell_type","predicted","observed"],[[r["ds"],r["ct"],r["pred"],r["obs"]] for r in V])
# f
panel(fig,.01,ym(33),"f","Checklist for co-expression studies"); f=fig.add_axes([.02,ym(3),.965,ym(27)]); f.set(xlim=(0,100),ylim=(0,100)); f.axis("off")
for i,(t,u) in enumerate([("Report every setting","Network type, β, tree cutting,\nmerging, software version"),("Change the settings","Show which conclusions change;\nsurviving is not proof by itself"),("Split by donor","Check that conclusions replicate\nin donors not used to find them"),("Do not rely on one hit","No claim that rests on a single\nmodule or the top-ranked factor")]):
    x=i*25.25; f.add_patch(FancyBboxPatch((x,14),24.2,78,boxstyle="round,pad=0,rounding_size=.8",mutation_aspect=3.6,fc=FILL,ec="none")); f.add_patch(mpl.patches.Rectangle((x+1.4,60),2.1,18*.98,fc="white",ec=INK,lw=.9)); f.plot([x+1.8,x+2.25,x+3.1],[69,65,73.5],color=LEIDEN,lw=1.5,solid_capstyle="round",zorder=5); f.text(x+4.7,69,t,ha="left",va="center",fontsize=7.2,fontweight="bold"); f.text(x+1.4,38,u,ha="left",va="center",fontsize=6.4,linespacing=1.35)
W("fig6_components.csv",["dataset","cell_type","donors","sigma_d2","sigma_c2","tau2"],[[r["ds"],r["ct"],int(r["nd"]),r["sd2"],r["sc2"],r["tau2"]] for r in K]); W("fig6b_equal.csv",["dataset","cells_per_donor"],eq.items()); W("fig6_summary.csv",["quantity","at","median_over_datasets","min","max"],summ); save(fig,"Fig6"); [print(*[round(z,3) if isinstance(z,float) else z for z in s],sep=" | ") for s in summ]; print({k:round(v) for k,v in eq.items()})
