import csv, numpy as np; from figstyle import *; from matplotlib.patches import FancyBboxPatch
W=lambda n,h,r:(lambda f:(csv.writer(f).writerow(h),csv.writer(f).writerows(r),f.close()))(open(f"{SRC}/{n}","w",newline="")); R=lambda n:list(csv.DictReader(open(f"{SRC}/{n}")))
A=[("Open-access WGCNA articles, 2015–2025",8497),("Software: type found",307),("Software: no type found",8190),("No type found, but the text uses 'signed' or 'unsigned'",1351),("No type found and neither word used (counted as not stating)",6839),("Read: type-found group",60),("Read and confirmed: type-found group",58),("Read: words-used group",120),("Read and type stated: words-used group",49)]
assert A[1][1]+A[2][1]==A[0][1] and A[3][1]+A[4][1]==A[2][1]
W("fig1a.csv",["step","articles"],A)
B=[("2015–18",293,22.8,16.5,29.5,30.5,23.7,36.7),("2019–21",1750,12.2,9.1,15.3,13.1,10.0,16.3),("2022–25",6454,8.1,6.0,10.4,10.7,8.2,12.9)]
W("fig1b.csv",["period","articles","reported_pct_strict","strict_low","strict_high","reported_pct_broad","broad_low","broad_high"],B)
H=125*MM; fig=plt.figure(figsize=(FULL,H))
# a
a=fig.add_axes([.02,.555,.44,.385]); a.set(xlim=(0,100),ylim=(0,100)); a.axis("off"); panel(fig,.01,.95,"a","Literature audit")
a.text(0,97,"Network type = signed or unsigned. WGCNA asks twice (network and TOM);\nwe counted statements of the network type.",ha="left",va="top",fontsize=6,color=INK2,style="italic")
def box(x,y,w,h,t,fc=FILL,b=None,fs=6.3): a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0,rounding_size=2",fc=fc,ec="none")); a.text(x+w/2,y+h/2+(4 if b else 0),t,ha="center",va="center",fontsize=fs,linespacing=1.15); b and a.text(x+w/2,y+h/2-4.5,b,ha="center",va="center",fontsize=8,fontweight="bold")
def arr(x0,y0,x1,y1): a.annotate("",(x1,y1),(x0,y0),arrowprops=dict(arrowstyle="-|>",lw=.7,color=INK2,mutation_scale=6,shrinkA=0,shrinkB=0))
box(22,68,56,18,"WGCNA articles, 2015–2025","#E6F0F7","8,497")
box(0,42,30,17,"Software found a type",b="307"); box(36,42,64,17,"Software found no type",b="8,190"); arr(40,68,15,59.5); arr(60,68,68,59.5)
box(0,12,30,24,"60 read\n58 did state\nthe type"); box(36,12,31,24,"Uses 'signed' or\n'unsigned': 1,351\n120 read: 49 did\nstate the type"); box(69,12,31,24,"Neither word:\n6,839\ncounted as not\nstating the type")
arr(15,42,15,36.5); arr(52,42,51.5,36.5); arr(84,42,84.5,36.5)
a.text(50,4,"Corrected estimate: ~90% do not state the network type",ha="center",va="center",fontsize=7,fontweight="bold")
# b
b=fig.add_axes([.55,.60,.42,.31]); panel(fig,.49,.95,"b","Fewer articles stated the network type over time"); x=np.arange(3); y=np.array([r[2] for r in B]); lo=y-[r[3] for r in B]; hi=np.array([r[4] for r in B])-y
grid(b); b.errorbar(x,y,yerr=[lo,hi],fmt="none",ecolor=INK2,elinewidth=1,capsize=0); b.plot(x,y,"-",color=INK2,lw=1.2,zorder=2); b.plot(x,y,"o",color=INK,ms=6,mec="white",mew=1,zorder=3)
for i in x: b.text(i+.07,y[i]+.6,f"{y[i]:.1f}%",ha="left",va="bottom",fontsize=7)
b.set(xlim=(-.4,2.5),ylim=(0,32),ylabel="Articles (%)",yticks=[0,10,20,30]); b.set_xticks(x,[f"{r[0]}\nn = {r[1]:,}" for r in B])
# c
c=fig.add_axes([.075,.115,.37,.33]); panel(fig,.01,.485,"c","Switching signed (β = 12) to unsigned (β = 6) changes recovered factors"); P=R("fig1c_points.csv"); S={(r["source"],r["benchmark"]):r for r in R("fig1c_summary.csv")}; rng=np.random.default_rng(1); grid(c); tl=[]
for i,(s,t) in enumerate([("bulk","chip"),("bulk","perturb"),("sc","chip"),("sc","perturb")]):
    i=i+(.35 if s=="sc" else 0); v=[float(r["turnover"]) for r in P if r["source"]==s and r["benchmark"]==t and r["turnover"] not in("","NA","NaN")]; col=BULK if s=="bulk" else SC; q=S[s,t]; m,l,h=[100*float(q[k]) for k in("median","ci_low","ci_high")]; assert len(v)==int(q["n"])
    c.plot(i-.14+rng.uniform(-.13,.13,len(v)),[100*u for u in v],"o",ms=3,color=col,alpha=.45,mew=0); c.plot([i+.2]*2,[l,h],color=INK,lw=1); c.plot(i+.2,m,"D",ms=4.5,color=INK,mec="white",mew=.8); c.text(i+.29,m,f"{m:.0f}%",va="center",fontsize=7); tl.append((i,f"{'ChIP-seq' if t=='chip' else 'Perturbation'}\nn = {len(v)} of {int(q['n_total'])}"))
c.set(xlim=(-.45,3.95),ylim=(0,103),ylabel="Factors found under only one setting (%)",yticks=[0,25,50,75,100]); c.set_xticks([t[0] for t in tl],[t[1] for t in tl]); c.text(.5,-.265,"Bulk",transform=c.get_xaxis_transform(),ha="center",fontsize=7,fontweight="bold"); c.text(2.85,-.265,"Single-cell (for comparison)",transform=c.get_xaxis_transform(),ha="center",fontsize=7,fontweight="bold")
# d
d=fig.add_axes([.665,.115,.22,.33]); panel(fig,.49,.485,"d","Breast cancer: the WGCNA default puts ESR1 in no module"); D=R("fig1d.csv"); pos=[0,1,2,3.5,4.5,5.5]; grid(d,"x")
note={("signed","12"):"\n(reference)",("unsigned","6"):"\n(WGCNA default)"}; EX=2680
for p,r in zip(pos,D):
    n=int(r["genes_in_modules"]); dflt=r["type"]=="unsigned" and r["power"]=="6"; d.barh(p,n,height=.62,color=BULK); d.text(n+40,p,f"{n:,}",va="center",fontsize=6.5,fontweight="bold" if dflt else "normal",bbox=dict(fc="white",ec="none",pad=.6),zorder=4)
    ok=r["ESR1_in_module"]=="TRUE"; assert r["ESR1_in_module"] in("TRUE","FALSE") and (int(r["ESR1_module_size"])>0)==ok
    d.text(EX,p,"Yes" if ok else "No",ha="center",va="center",fontsize=6.5 if ok else 7,fontweight="normal" if ok else "bold",color=INK2 if ok else INK,clip_on=False)
d.text(EX,-.75,"ESR1 in\na module?",ha="center",va="bottom",fontsize=6.5,fontweight="bold",linespacing=1.1)
d.set(ylim=(6.1,-.6),xlim=(0,2000),xticks=[0,1000,2000],xlabel=""); d.text(1000,6.95,"Genes in a module (of 2,000)",ha="center",va="top",fontsize=7); d.set_xticklabels(["0","1,000","2,000"])
d.set_yticks(pos,[f"{r['type'].capitalize()}, β = {r['power']}"+note.get((r["type"],r["power"]),"") for r in D]); d.tick_params(axis="y",length=0); d.spines["left"].set_color(INK2)
for t,r in zip(d.get_yticklabels(),D):
    if r["type"]=="unsigned" and r["power"]=="6": t.set_fontweight("bold")
save(fig,"Fig1")
