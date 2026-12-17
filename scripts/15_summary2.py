import pandas as pd,glob
from scipy.stats import wilcoxon
pd.set_option('display.width',250,'display.max_rows',500,'display.max_colwidth',130)
L=lambda n:pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f'results/comp/*_{n}.csv')) if __import__('os').path.getsize(f)>5])
I,G,S,Y,C=[L(n) for n in ['info','components','cox','cos80','cv5']]
print('ERR',(Y.method=='ERR').sum(),(C.method=='ERR').sum(),'types',I.type.nunique(),S.type.nunique(),C.type.nunique())
print(I.pivot(index='type',columns='input',values='K').join(I[I.input=='STAR_2000'].set_index('type')[['N','mp','shuffle']]).round(2).to_string())
A=S[S.set=='adj'].copy(); A['key']=A.input+':'+A.method
print(A.groupby('key').agg(cancers=('type','nunique'),tested=('q','size'),sig=('q',lambda x:(x<.05).sum())).join(A[A.q<.05].groupby('key').type.nunique().rename('cancers_sig')))
print(A.assign(s=A.q<.05).pivot_table(index='type',columns='key',values='s',aggfunc='sum').astype('Int64').to_string())
X=A[(A.key=='STAR_2000:RMT_component')&(A.q<.05)].merge(G[G.input=='STAR_2000'][['type','module','cos80','top']],on=['type','module']); X.to_csv('results/components_star2000_significant.csv',index=False); print(X[['type','module','n','events','covars','HR','lo','hi','q','cos80','top']].round(3).to_string())
g=G[G.input.isin(['STAR_2000','STAR_5000','PanCan_2000','MAD5000'])].groupby(['input','type']).cos80.mean().unstack(0); print('cos80 median of cancers',g.median().round(3).to_dict())
def cmp(T,v):
  q=T[T.method!='ERR'].groupby(['type','method'])[v].mean().unstack(); print('==',v,len(q),q.median().round(3).to_dict())
  for a in [m for m in q if m!='RMT_component']:
    d=(q.RMT_component-q[a]).dropna(); print(' component -',a,f'n={len(d)} diff={d.median():+.3f} higher={(d>0).sum()} p={wilcoxon(d).pvalue:.2g}')
  return q
cmp(Y,'cos').to_csv('results/summary_cos80.csv'); cmp(C,'cindex').to_csv('results/summary_cv5.csv')
l=G[(G.input=='STAR_2000')&(G.lam_genes==4)].copy(); l['a']=l.lam_weight.abs(); l=l.sort_values('a').groupby('type').tail(1).merge(A[A.key=='STAR_2000:RMT_component'][['type','module','HR','q']],how='left',on=['type','module']); print('laminin-like component'); print(l[['type','module','lam_weight','cos80','HR','q','top']].sort_values('lam_weight',ascending=False).round(3).to_string())
