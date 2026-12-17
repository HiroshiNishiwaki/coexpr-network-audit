# Upper bound and reading sample for network-type reporting (追記2 of the trend pre-registration).
import csv,re,html,random,collections,json
TAG=re.compile(r"<[^>]+>"); S=re.compile(r"\b(?:un)?signed(?:hybrid)?\b",re.I)
per=lambda y:"2015-18" if y<=2018 else "2019-21" if y<=2021 else "2022-25"
C=collections.defaultdict(collections.Counter); pool=collections.defaultdict(list); ctx={}
for r in csv.DictReader(open("results/pmc_trend/all.csv")):
    y=int(r["year"]); i=r["pmcid"]; i=i if i.startswith("PMC") else "PMC"+i
    t=html.unescape(TAG.sub(" ",open(f"data/pmc_trend/split/{y}/{i}.xml",encoding="utf-8",errors="replace").read()))
    t=re.sub(r"\s+"," ",re.sub("[‐-—−]","-",t.replace("­","")))
    m=list(S.finditer(t)); auto=r["netype"]!="NR"
    C[y]["n"]+=1; C[y]["word"]+=bool(m); C[y]["auto"]+=auto; C[y]["word_NR"]+=bool(m) and not auto
    if m or auto:
        pool[(per(y),"auto" if auto else "NR")].append(i)
        out=[];last=-999
        for q in m:
            if q.start()-last>150: out.append(t[max(0,q.start()-130):q.end()+110]); last=q.start()
        ctx[i]=(y,r["netype"],out)
print("year n word% auto% word_but_NR")
for y in sorted(C): c=C[y]; print(y,c["n"],round(100*c["word"]/c["n"],1),round(100*c["auto"]/c["n"],1),c["word_NR"])
random.seed(20261216); smp=[]
for k in sorted(pool):
    v=sorted(pool[k]); s=random.sample(v,min(len(v),40 if k[1]=="NR" else 20)); print(k,"pool",len(v),"sample",len(s))
    smp+=[dict(period=k[0],group=k[1],pmcid=i,year=ctx[i][0],auto=ctx[i][1],ctx=ctx[i][2]) for i in s]
json.dump(smp,open("results/pmc_trend/type_reading_sample.json","w"),ensure_ascii=False,indent=0)
