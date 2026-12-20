import csv, math, numpy as np; from scipy.stats import wilcoxon; from figstyle import *; from matplotlib.patches import FancyBboxPatch
ROOT=os.path.dirname(os.path.dirname(HERE)); fl=lambda s: float(s) if s not in("","NA","NaN") else math.nan; summ=[]
rd=lambda p: list(csv.DictReader(open(f"{ROOT}/{p}"))); get=lambda p,t: [r for r in rd(f"exploratory/{p}/by_dataset.csv") if r["test"]==r["me"]=="hsH" and r["truth"]==t]
def W(n,h,r):
    with open(f"{SRC}/{n}","w",newline="") as f: o=csv.writer(f); o.writerow(h); o.writerows(r)
H=180*MM; fig=plt.figure(figsize=(FULL,H)); ym=lambda mm: mm/180; yo=lambda mm: ym(mm+22)
# a
panel(fig,.01,yo(150),"a","Independent test, fixed before any expression data were seen"); a=fig.add_axes([.02,yo(92),.47,ym(54)]); a.set(xlim=(0,100),ylim=(0,100)); a.axis("off")
B=[("2,308 public data sets in the index",None,FILL),("68 data sets from 53 studies","Human tissue, whole cells, 10x, 8–100 donors; used studies excluded",FILL),("44 studies in random order","One data set per study, at most two per tissue",FILL),("First 20 studies: 58 cell types","Hotspot + Harmony scored once, same settings and threshold","#E6F0F7")]
for i,(t,u,c) in enumerate(B):
    y=80-i*26; a.add_patch(FancyBboxPatch((4,y),90,18,boxstyle="round,pad=0,rounding_size=2",fc=c,ec="none")); a.text(49,y+(13 if u else 9),t,ha="center",va="center",fontsize=7,fontweight="bold"); u and a.text(49,y+5,u,ha="center",va="center",fontsize=6.2)
    if i: a.annotate("",(49,y+18.6),(49,y+25.6),arrowprops=dict(arrowstyle="-|>",lw=.7,color=INK2,mutation_scale=6,shrinkA=0,shrinkB=0))
# b
panel(fig,.53,yo(150),"b","Threshold met in development, not in independent data"); b=fig.add_axes([.69,yo(106),.295,ym(37)]); grid(b,"x"); b.axvline(1,color=INK2,lw=.8); b.axvline(.85,color=INK,lw=1,ls=(0,(3,1.5))); pb=[]
XM=2.75
for i,(n,p,mk) in enumerate([("Development","results","D"),("Independent","confirm/results","o")]):
    R=get(p,"chip"); A=np.array([[fl(r["rsig"]),fl(r["rtop"])] for r in R]); m=np.nanmedian(A,axis=0).mean(); g=np.random.default_rng(20261216); q=np.concatenate([np.nanmedian(A[g.integers(0,len(A),(100000,len(A)))],axis=1).mean(1) for _ in range(10)]); l,h=np.percentile(q,[2.5,97.5]); v=np.nanmean(A,axis=1); assert v.max()<XM
    b.plot(v,i+.2+np.random.default_rng(1).uniform(-.09,.09,len(v)),"o",ms=3,color=HOTSPOT,alpha=.45,mew=0); b.plot([l,h],[i-.14]*2,color=INK,lw=1); b.plot(m,i-.14,"D",ms=4.8,color=INK,mec="white",mew=.8,zorder=4); b.text(h+.07,i-.14,f"{m:.3f} ({l:.2f}–{h:.2f})",va="center",fontsize=6.5)
    pb+=[[n,r["ds"],*["" if not math.isfinite(z) else z for z in x],y] for r,x,y in zip(R,A,v)]; summ.append(["b",n,len(R),int(np.isfinite(A[:,0]).sum()),"","",m,l,h,"",int((v>1).sum()),int((v<1).sum())])
b.set(ylim=(1.5,-.5),xlim=(.4,XM),xticks=[.5,1,1.5,2,2.5],xlabel="Ratio (below 1, more stable)"); b.set_yticks([0,1],["Development\n(11 data sets)","Independent\n(20 data sets)"]); b.tick_params(axis="y",length=0); b.text(.84,-.56,"Threshold 0.85",ha="right",va="bottom",fontsize=6)
# c
O={f"C{int(r['order']):02d}":r["tissue"] for r in rd("exploratory/confirm/selected_order.csv")}; SH={"cortex of kidney":"Kidney cortex","skin of body":"Skin","skin of prepuce of penis":"Foreskin","peripheral zone of prostate":"Prostate","epithelium of small intestine":"Small intestine epithelium","carotid artery segment":"Carotid artery","axillary lymph node":"Axillary lymph node","lung parenchyma":"Lung parenchyma","lingula of left lung":"Lung, lingula","left atrium auricular region":"Left atrial appendage","dorsolateral prefrontal cortex":"Prefrontal cortex"}
C=sorted([x for x in pb if x[0]=="Independent"],key=lambda x:x[4]); up=sum(x[4]>1 for x in C); panel(fig,.01,ym(104),"c",f"Independent data sets: ratio above 1 in {up} of {len(C)}"); c=fig.add_axes([.21,ym(12),.27,ym(88)]); grid(c,"x"); c.axvline(1,color=INK2,lw=.8); c.axvline(.85,color=INK,lw=1,ls=(0,(3,1.5)))
for i,x in enumerate(C): c.plot([1,x[4]],[i,i],color="#C9BBD9",lw=1,zorder=1); c.plot(x[4],i,"o",ms=4.4,color=HOTSPOT if x[2]!="" else "white",mec=HOTSPOT,mew=.9,zorder=3)
c.set(ylim=(len(C)-.4,-.6),xlim=(.4,XM),xticks=[.5,1,1.5,2,2.5],xlabel="Ratio to hdWGCNA"); c.set_yticks(range(len(C)),[SH.get(O[x[1]],O[x[1]].capitalize()) for x in C]); c.tick_params(axis="y",length=0,labelsize=6.2)
hol=[i for i,x in enumerate(C) if x[2]==""]; c.plot(1.42,1.5,"o",ms=4.4,color="white",mec=HOTSPOT,mew=.9); c.text(1.5,1.5,"Top 20 ratio only\n(too few significant factors)",va="center",fontsize=6,linespacing=1.15)
# d, e
def slope(p,x0,w,t,k,lab,ylab,yl,tk,fmt,y0=60,hh=33,per=False):
    R=get("confirm/results",t); s=np.array([fl(r[k+".0"])/(fl(r["nmod.0"]) if per else 1) for r in R]); h=np.array([fl(r[k])/(fl(r["nmod"]) if per else 1) for r in R]); d=h-s; z=d[np.abs(d)>1e-12]; pv=wilcoxon(z).pvalue; ax=fig.add_axes([x0,ym(y0),w,ym(hh)]); grid(ax); ax.plot([0,1],[s,h],color="#BDBDBD",lw=.6,zorder=1)
    for x,v,c_,o,ha in((0,s,WGCNA,-.16,"right"),(1,h,HOTSPOT,.16,"left")): ax.plot([x]*len(v),v,"o",ms=3,color=c_,alpha=.6,mew=0,zorder=2); m=np.median(v); ax.plot(x+o,m,"D",ms=4.5,color=INK,mec="white",mew=.8,zorder=4); ax.annotate(fmt.format(m),(x+o,m),xytext=(-4 if x==0 else 4,0),textcoords="offset points",ha=ha,va="center",fontsize=7)
    ax.text(.03,.99,f"P = {pv:.3f}" if .001<=pv<.1 else f"P = {pv:.2f}" if pv>=.1 else "P < 0.001",transform=ax.transAxes,va="top",fontsize=6.5); ax.set(xlim=(-1.85,2.85),ylim=yl,yticks=tk); ax.set_ylabel(ylab,labelpad=2); ax.set_xticks([]); ax.text(.5,-.04,f"{lab}\nhigher in {int((d>0).sum())} of {len(d)}",transform=ax.transAxes,ha="center",va="top",fontsize=6.5)
    assert min(s.min(),h.min())>=yl[0] and max(s.max(),h.max())<=yl[1]; summ.append([p,lab,len(d),"",np.median(s),np.median(h),np.median(d),"","",pv,int((d>0).sum()),int((d<0).sum())]); return [[lab,r["ds"],x,y,y-x] for r,x,y in zip(R,s,h)]
panel(fig,.53,ym(104),"d","Perturbation recovery rose; ChIP-seq did not"); pd_=slope("d",.575,.105,"chip","net","ChIP-seq","Net recovery",(-2,28),[0,5,10,15,20,25],"{:.1f}")+slope("d",.725,.105,"perturb","net","Perturbation","",(-110,290),[-100,0,100,200],"{:.0f}")
panel(fig,.53,ym(47),"f","Recovery per module (exploratory, post hoc)"); pf_=slope("f",.575,.105,"chip","net","ChIP-seq","Net recovery\nper module",(-.3,7.6),[0,2,4,6],"{:.2f}",14,25,True)+slope("f",.725,.105,"perturb","net","Perturbation","",(-14,60),[0,20,40],"{:.1f}",14,25,True)
fig.text(.86,ym(36),"Net recovery divided\nby module number;\nnot a full adjustment:\nmodule size and the\nnumber of tests differ",fontsize=6,va="top",color=INK2,linespacing=1.3)
panel(fig,.855,ym(104),"e","Number of modules"); pe=slope("e",.885,.105,"chip","nmod","Module number\nnot matched;","",(0,17.5),[0,5,10,15],"{:.1f}")
K=fig.add_axes([.53,ym(97),.46,ym(4)]); K.set(xlim=(0,100),ylim=(0,1)); K.axis("off")
for x,t,c_ in((10,"hdWGCNA",WGCNA),(32,"Hotspot + Harmony",HOTSPOT)): K.plot(x,.5,"o",ms=4,color=c_,mew=0); K.text(x+2,.5,t,va="center",fontsize=6.5)
W("fig5a.csv",["step","datasets","studies"],[["Public index",2308,""],["Met the criteria",68,53],["One per study, at most two per tissue",44,44],["Scored",20,20]]); W("fig5b_points.csv",["set","dataset","ratio_significant","ratio_top20","mean_ratio"],pb); W("fig5c.csv",["dataset","tissue","ratio_significant","ratio_top20","mean_ratio"],[[x[1],O[x[1]],*x[2:]] for x in C]); W("fig5d_points.csv",["benchmark","dataset","wgcna","hotspot_harmony","difference"],pd_); W("fig5e_points.csv",["label","dataset","wgcna","hotspot_harmony","difference"],pe); W("fig5f_points.csv",["benchmark","dataset","wgcna","hotspot_harmony","difference"],pf_)
W("fig5_summary.csv",["panel","condition","n","n_significant_ratio","median_wgcna","median_hotspot_harmony","ratio_or_median_difference","ci_low","ci_high","wilcoxon_p","n_higher","n_lower"],summ); save(fig,"Fig5"); [print(*[round(x,4) if isinstance(x,float) else x for x in r],sep=" | ") for r in summ]
