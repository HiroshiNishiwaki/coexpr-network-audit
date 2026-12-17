import pandas as pd,numpy as np,os
from scipy.stats import wilcoxon
co=pd.read_csv('results/cohorts.csv').set_index('type'); M=['RMT','RMT_varimax','WGCNA','WGCNA_matched']
S=[];V=[];C=[];err=0
for t in co.index:
  s=pd.read_csv(f'results/{t}_stability.csv'); err+=(s.method=='ERR').sum(); s=s[s.method!='ERR']; s['type']=t; S.append(s)
  f=f'results/{t}_survival.csv'
  if os.path.getsize(f)>5: v=pd.read_csv(f); v['type']=t; V.append(v)
  f=f'results/{t}_cv.csv'
  if os.path.exists(f) and os.path.getsize(f)<5: print('empty cv',t)
  elif os.path.exists(f): c=pd.read_csv(f); err+=(c.method=='ERR').sum(); c=c[c.method!='ERR']; c['type']=t; C.append(c)
S=pd.concat(S);V=pd.concat(V);C=pd.concat(C); print('errors',err)
mod=pd.read_csv('results/modules_full.csv') # from R
st=S.groupby(['type','method'])[['ari_all','ari_assigned','jaccard','assigned','k1']].mean().reset_index(); st.to_csv('results/summary_stability.csv',index=False)
sv=V.groupby(['type','set','endpoint','method']).agg(n=('n','max'),events=('events','max'),tested=('p','size'),sig=('fdr',lambda x:(x<.05).sum()),minp=('p','min')).reset_index(); sv.to_csv('results/summary_survival.csv',index=False)
c=C.groupby(['type','endpoint','method']).cindex.agg(['mean','count']).reset_index(); p=c.pivot(index=['endpoint','type'],columns='method',values='mean').reindex(columns=['clinical']+M); p.to_csv('results/summary_cindex.csv')
def pr(a,b): 
  d=(a-b).dropna()
  if not d.any(): return 'identical'
  return f'n={len(d)} diff={d.median():+.3f} higher={int((d>0).sum())} p={wilcoxon(d).pvalue:.2g}'
pd.set_option('display.width',220,'display.max_rows',500)
print('== HNSC'); print(mod[mod.type=='HNSC']); print(st[st.type=='HNSC'].round(3)); print(sv[sv.type=='HNSC']); print(V[(V.type=='HNSC')&(V.fdr<.05)].round(4).to_string()); print(p.xs('HNSC',level='type').round(3))
for k in ['ari_all','ari_assigned','jaccard']:
  h=S[S.type=='HNSC'].pivot(index='b',columns='method',values=k); print(k,'HNSC splits with RMT>WGCNA',(h.RMT>h.WGCNA).sum(),' varimax>WGCNA',(h.RMT_varimax>h.WGCNA).sum(),'of',len(h))
print('== pan: module number'); w=mod.pivot(index='type',columns='method',values='modules')[M]; w['K']=mod.groupby('type').K.first(); w['power']=mod.groupby('type').power.first(); w['fit']=mod.groupby('type').fit.first(); print(w.join(co[['n']]).to_string()); print(w[M].describe().round(1))
print(mod.groupby('method').assigned.median())
for k in ['ari_all','ari_assigned','jaccard','assigned']:
  q=st.pivot(index='type',columns='method',values=k)[M]; print('==',k); print(q.median().round(3).to_dict())
  for a,b in [('RMT','WGCNA'),('RMT','WGCNA_matched'),('RMT_varimax','WGCNA'),('WGCNA_matched','WGCNA')]: print(a,'-',b,pr(q[a],q[b]),'| n>=100:',pr(q[a][co.n>=100],q[b][co.n>=100]))
print(st.pivot(index='type',columns='method',values='ari_all')[M].round(2).to_string())
print('== survival adj'); a=sv[(sv.set=='adj')]
for y in ['OS','PFI']:
  g=a[a.endpoint==y]; print(y); print(g.groupby('method').agg(cancers=('type','size'),with_sig=('sig',lambda x:(x>0).sum()),tested=('tested','sum'),sig=('sig','sum'))); print(g.pivot(index='type',columns='method',values='sig')[M].T.to_string())
  q=p.loc[y].dropna(); print('cindex median',q.median().round(3).to_dict())
  for u,v in [('RMT','clinical'),('RMT_varimax','clinical'),('WGCNA','clinical'),('RMT','WGCNA'),('RMT','WGCNA_matched'),('RMT_varimax','WGCNA')]: print(u,'-',v,pr(q[u],q[v]))
print(p.round(3).to_string())
