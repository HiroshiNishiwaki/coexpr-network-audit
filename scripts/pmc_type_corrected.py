# Corrected network-type reporting rates by period (追記2/3 of the trend pre-registration).
import json,csv,random
d=json.load(open("results/pmc_trend/type_reading_sample.json"))
STRICT={1,8,10,11,12,13,16,17,18,22,23,24,25,28,31,34,35,38,39, 61,65,68,69,74,75,76,83,84,85,86,92,93,95,96,99,
        120,122,127,129,131,133,134,136,139,147,150,156,157,158}
BROAD={2,3,5,7,9,20,27,29,32,36,37, 70,71, 121,126,132,138,143,153,154}
FALSEPOS={41,45}   # auto-positive, but only a general description of the method
with open("results/pmc_trend/type_reading_labels.csv","w") as f:
    w=csv.writer(f); w.writerow(["idx","period","group","pmcid","year","auto","label"])
    for n,r in enumerate(d):
        l=("general_only" if n in FALSEPOS else "strict") if r["group"]=="auto" else "strict" if n in STRICT else "broad_only" if n in BROAD else "none"
        w.writerow([n,r["period"],r["group"],r["pmcid"],r["year"],r["auto"],l])
N={"2015-18":(293,31,82),"2019-21":(1750,85,321),"2022-25":(6454,191,948)}
random.seed(1); sim={}
for name,S in [("strict",STRICT),("broad",STRICT|BROAD)]:
    tot=0
    for p,(n,a,q) in N.items():
        A=[i for i,r in enumerate(d) if r["period"]==p and r["group"]=="auto"]; Q=[i for i,r in enumerate(d) if r["period"]==p and r["group"]=="NR"]
        ka=sum(i not in FALSEPOS for i in A); kq=sum(i in S for i in Q); e=a*ka/len(A)+q*kq/len(Q); tot+=e
        s=[]
        for _ in range(20000):
            r=(a*random.betavariate(ka+.5,len(A)-ka+.5)+q*random.betavariate(kq+.5,len(Q)-kq+.5))/n
            s.append(random.betavariate(r*n+.5,n-r*n+.5))
        sim[name,p]=s; o=sorted(s)
        print(f"{name:6s} {p} N={n} auto={100*a/n:.1f}% precision={ka}/{len(A)} missed={kq}/{len(Q)} corrected={100*e/n:.1f}% (95% {100*o[500]:.1f}-{100*o[19500]:.1f}) extractor sens={a*ka/len(A)/e:.2f}")
    print(f"  {name} overall reported {100*tot/8497:.1f}% -> unreported {100-100*tot/8497:.1f}%")
    for x,y in [("2015-18","2019-21"),("2019-21","2022-25"),("2015-18","2022-25")]:
        z=sorted(100*(u-v) for u,v in zip(sim[name,x],sim[name,y])); print(f"  drop {x} -> {y}: {z[10000]:.1f} pt (95% {z[500]:.1f} to {z[19500]:.1f})")
