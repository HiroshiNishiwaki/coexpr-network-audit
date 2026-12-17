# Batch 2: parse GSE2658, GSE10846, GSE32894, GSE21653 (rules fixed in 判定基準_外部拡張2_計算前.md)
import sys,gzip,os,re,numpy as np,pandas as pd
D='./data/geo/'
def num(s):
    try: return float(str(s).strip())
    except: return np.nan
def parse(g,mode):
    f=D+g+'_series_matrix.txt.gz'; ch={}; gsm=None
    with gzip.open(f,'rt',errors='replace') as h:
        for ln in h:
            if ln.startswith('!series_matrix_table_begin'): break
            if ln.startswith('!Sample_geo_accession'): gsm=[x.strip('"') for x in ln.rstrip('\n').split('\t')[1:]]
            elif ln.startswith('!Sample_characteristics_ch1'):
                v=[x.strip('"') for x in ln.rstrip('\n').split('\t')[1:]]
                if mode=='bracket':
                    m=re.match(r'\[([A-Za-z0-9_]+)=',v[0] or '')
                    if not m: continue
                    k=m.group(1)
                    val=[(re.match(r'\[[A-Za-z0-9_]+=(.*?)(?: \(|\])',x or '').group(1) if re.match(r'\[[A-Za-z0-9_]+=',x or '') else '') for x in v]
                elif mode=='last':
                    k=v[0].rsplit(':',1)[0].strip()
                    val=[x.rsplit(':',1)[1].strip() if ':' in x else '' for x in v]
                else:
                    k=v[0].split(':')[0].strip()
                    val=[x.split(':',1)[1].strip() if ':' in x else '' for x in v]
                if k not in ch: ch[k]=val
        hdr=[x.strip('"') for x in next(h).rstrip('\n').split('\t')]
        rows=[ln.rstrip('\n').split('\t') for ln in h if not ln.startswith('!series_matrix_table_end')]
    cl=pd.DataFrame(ch); cl.insert(0,'gsm',gsm)
    E=pd.DataFrame(rows,columns=hdr).set_index(hdr[0]); E.index=[i.strip('"') for i in E.index]
    return E.apply(pd.to_numeric,errors='coerce'),cl
SPEC={
 'GSE2658':dict(plat='GPL570',mode='bracket',ev=lambda c:c['SURIND'].map(num),tm=lambda c:c['SURTIM'].map(num)*30.44,
    age=None,st=None,keep=None,endp='DSS'),
 'GSE10846':dict(plat='GPL570',mode='last',ev=lambda c:c['Clinical info: Follow up status'].map({'DEAD':1.0,'ALIVE':0.0}),
    tm=lambda c:c['Clinical info: Follow up years'].map(num)*365.25,age=lambda c:c['Age'].map(num),
    st=lambda c:c['Clinical info: Stage'].map(num).ge(3).astype(float),keep=None,endp='OS'),
 'GSE32894':dict(plat='GPL6947',mode='colon',ev=lambda c:c['dod_event_(yes/no)'].map({'yes':1.0,'no':0.0}),
    tm=lambda c:c['time_to_dod_(months)'].map(num)*30.44,age=lambda c:c['age'].map(num),
    st=lambda c:(c['tumor_stage']=='T4').astype(float),keep=lambda c:c['dod_excluded_(yes/no)']!='yes',endp='DSS'),
 'GSE21653':dict(plat='GPL570',mode='colon',ev=lambda c:c['dfs evt'].map(num),tm=lambda c:c['dfs time (months)'].map(num)*30.44,
    age=lambda c:c['age at diagnosis'].map(num),st=lambda c:(c['pt']=='pT4').astype(float),keep=None,endp='DFS'),
}
for g,sp in SPEC.items():
    od=D+'proc/'+g; os.makedirs(od,exist_ok=True)
    if os.path.exists(od+'/expr.f4'): print(g,'already done',flush=True); continue
    E,cl=parse(g,sp['mode'])
    if E.shape[0]<100: print(g,'SKIP: empty expression table',flush=True); open(od+'/SKIP.txt','w').write('empty'); continue
    assert list(E.columns)==list(cl.gsm), g
    mx=float(np.nanmax(E.values)); tr='none'
    if mx>50: E=np.log2(E.clip(lower=0)+1); tr='log2'
    A=pd.read_csv(D+sp['plat']+'_symbols.tsv',sep='\t',dtype=str).dropna()
    A=A[(~A.symbol.str.contains('///',na=False))&(A.symbol.str.len()>0)]
    m=dict(zip(A.ID,A.symbol)); sym=pd.Series([m.get(str(i)) for i in E.index],index=E.index)
    E=E[sym.notna().values]; sym=sym[sym.notna()]
    mu=E.mean(axis=1); keep=mu.groupby(sym.values).idxmax()
    E=E.loc[keep.values]; E.index=keep.index; E=E[~E.index.duplicated()].dropna(how='any')
    C=pd.DataFrame({'gsm':cl.gsm})
    C['OS']=sp['ev'](cl).values; C['tm']=sp['tm'](cl).values
    C['age']=sp['age'](cl).values if sp['age'] else np.nan
    C['st4']=sp['st'](cl).values if sp['st'] else np.nan
    C['hpv']=np.nan; C['endp']=sp['endp']
    k=pd.Series(True,index=cl.index) if sp['keep'] is None else sp['keep'](cl).fillna(False)
    C['use']=k.values; E=E.loc[:,C.gsm[C.use].tolist()]; C=C[C.use]
    ok=C.OS.notna()&C.tm.notna()&(C.tm>0)
    pd.DataFrame({'gene':E.index}).to_csv(od+'/genes.csv',index=False)
    C.to_csv(od+'/clin.csv',index=False); E.to_numpy('f4').T.tofile(od+'/expr.f4')
    print(f"{g}: {E.shape[0]} genes x {E.shape[1]} samples | {tr} | usable {int(ok.sum())} events {int(C.OS[ok].sum())} | {sp['endp']}",flush=True)
