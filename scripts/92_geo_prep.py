# Parse each frozen GEO cohort's series matrix into a gene x sample matrix + clinical table.
# Preprocessing rules fixed in results/check/判定基準_外部拡張_計算前.md
import sys,gzip,os,re,numpy as np,pandas as pd
D='./data/geo/'
def mid(s):
    m=re.findall(r'\d+',str(s))
    return (int(m[0])+int(m[1]))/2 if len(m)==2 else (float(m[0]) if len(m)==1 else np.nan)
def num(s):
    try: return float(str(s).replace(',','.'))
    except: return np.nan
SPEC={
 'GSE41613':dict(plat='GPL570',keep=None,ev=lambda c:(c['vital'].str.startswith('Dead')).astype(float),
   tm=lambda c:c['fu time'].map(num)*30.44, age=lambda c:c['age'].map(mid), st=lambda c:(c['tumor stage']=='III/IV').astype(float), hpv=None, endp='OS'),
 'GSE117973':dict(plat='GPL10558',keep=None,ev=lambda c:c['dss event'].map(num),
   tm=lambda c:c['dss months'].map(num)*30.44, age=lambda c:c['age (years)'].map(num),
   st=lambda c:c['t status'].astype(str).str.startswith('4').astype(float), hpv=lambda c:(c['hpv infection']=='yes').astype(float), endp='DSS'),
 'GSE39582':dict(plat='GPL570',keep=lambda c:c['dataset']!='Non Tumoral',ev=lambda c:c['os.event'].map(num),
   tm=lambda c:c['os.delay (months)'].map(num)*30.44, age=lambda c:c['age.at.diagnosis (year)'].map(num),
   st=lambda c:(c['tnm.stage']=='4').astype(float), hpv=None, endp='OS'),
 'GSE84437':dict(plat='GPL6947',keep=None,ev=lambda c:c['death'].map(num),
   tm=lambda c:c['duration overall survival'].map(num)*30.44, age=lambda c:c['age'].map(num),
   st=lambda c:(c['ptstage']=='T4').astype(float), hpv=None, endp='OS'),
 'GSE68465':dict(plat='GPL96',keep=lambda c:c['disease_state']!='Normal',ev=lambda c:c['vital_status'].map({'Dead':1.0,'Alive':0.0}),
   tm=lambda c:c['mths_to_last_clinical_assessment'].map(num)*30.44, age=lambda c:c['age'].map(num),
   st=lambda c:c['disease_stage'].astype(str).str.extract(r'pT(\d)')[0].map(num).ge(3).astype(float), hpv=None, endp='OS'),
 'GSE37642-GPL96':dict(plat='GPL96',keep=None,ev=lambda c:c['life status'].map({'dead':1.0,'alive':0.0}),
   tm=lambda c:c['overall survival (days)'].map(num), age=lambda c:c['age'].map(num), st=None, hpv=None, endp='OS'),
 'GSE87211':dict(plat='GPL13497',keep=lambda c:c['tissue']=='rectal tumor',ev=lambda c:c['death due to tumor'].map(num),
   tm=lambda c:c['survival time (month)'].map(num)*30.44, age=lambda c:c['age'].map(num),
   st=lambda c:c['depth of invasion after rct'].map(num).ge(4).astype(float), hpv=None, endp='DSS'),
 'GSE20685':dict(plat='GPL570',keep=None,ev=lambda c:c['event_death'].map(num),
   tm=lambda c:c['follow_up_duration (years)'].map(num)*365.25, age=lambda c:c['age at diagnosis'].map(num),
   st=lambda c:c['m_stage'].map(num).gt(0).astype(float), hpv=None, endp='OS'),
 'GSE30219':dict(plat='GPL570',keep=lambda c:c['status'].str.upper().isin(['DEAD','ALIVE']),
   ev=lambda c:c['status'].str.upper().map({'DEAD':1.0,'ALIVE':0.0}),
   tm=lambda c:c['follow-up time (months)'].map(num)*30.44, age=lambda c:c['age at surgery'].map(num),
   st=lambda c:(c['pt stage']=='T4').astype(float), hpv=None, endp='OS'),
 'GSE44001':dict(plat='GPL14951',keep=None,ev=lambda c:c['status_of_dfs'].map(num),
   tm=lambda c:c['disease_free_survival_(dfs)_(months)'].map(num)*30.44, age=None,
   st=lambda c:(c['Stage']=='IIA').astype(float), hpv=None, endp='DFS'),
}
def load(g):
    f=D+g+'_series_matrix.txt.gz'; chars={}; gsm=None
    with gzip.open(f,'rt',errors='replace') as h:
        for ln in h:
            if ln.startswith('!series_matrix_table_begin'): break
            if ln.startswith('!Sample_geo_accession'): gsm=[x.strip('"') for x in ln.rstrip('\n').split('\t')[1:]]
            elif ln.startswith('!Sample_characteristics_ch1'):
                v=[x.strip('"') for x in ln.rstrip('\n').split('\t')[1:]]
                k=v[0].split(':')[0].strip()
                if k not in chars: chars[k]=[x.split(':',1)[1].strip() if ':' in x else '' for x in v]
        hdr=[x.strip('"') for x in next(h).rstrip('\n').split('\t')]
        rows=[ln.rstrip('\n').split('\t') for ln in h if not ln.startswith('!series_matrix_table_end')]
    cl=pd.DataFrame(chars); cl.insert(0,'gsm',gsm)
    if not rows or len(rows[0])<2: return None,cl,'empty expression table'
    E=pd.DataFrame(rows,columns=hdr).set_index(hdr[0]); E.index=[i.strip('"') for i in E.index]
    E=E.apply(pd.to_numeric,errors='coerce')
    return E,cl,None
for g,sp in SPEC.items():
    od=D+'proc/'+g; os.makedirs(od,exist_ok=True)
    if os.path.exists(od+'/expr.f4'): print(g,'done already',flush=True); continue
    E,cl,err=load(g)
    if err: print(g,'SKIP:',err,flush=True); open(od+'/SKIP.txt','w').write(err); continue
    assert list(E.columns)==list(cl.gsm), g+' order'
    mx=float(np.nanmax(E.values)); 
    if mx>50: E=np.log2(E.clip(lower=0)+1); tr='log2'
    else: tr='none'
    A=pd.read_csv(D+sp['plat']+'_symbols.tsv',sep='\t',dtype=str).dropna()
    A=A[(~A.symbol.str.contains('///',na=False))&(A.symbol.str.len()>0)]
    m=dict(zip(A.ID,A.symbol)); sym=pd.Series([m.get(str(i)) for i in E.index],index=E.index)
    E=E[sym.notna().values]; sym=sym[sym.notna()]
    mu=E.mean(axis=1); keep=mu.groupby(sym.values).idxmax()
    E=E.loc[keep.values]; E.index=keep.index; E=E[~E.index.duplicated()].dropna(how='any')
    # clinical
    C=pd.DataFrame({'gsm':cl.gsm})
    C['OS']=sp['ev'](cl).values; C['tm']=sp['tm'](cl).values
    C['age']=sp['age'](cl).values if sp['age'] else np.nan
    C['st4']=sp['st'](cl).values if sp['st'] else np.nan
    C['hpv']=sp['hpv'](cl).values if sp['hpv'] else np.nan
    C['endp']=sp['endp']
    k=pd.Series(True,index=cl.index) if sp['keep'] is None else sp['keep'](cl).fillna(False)
    C['use']=k.values
    E=E.loc[:,C.gsm[C.use].tolist()]; C=C[C.use]
    ok=C.OS.notna()&C.tm.notna()&(C.tm>0)
    pd.DataFrame({'gene':E.index}).to_csv(od+'/genes.csv',index=False)
    C.to_csv(od+'/clin.csv',index=False); E.to_numpy('f4').T.tofile(od+'/expr.f4')
    print(f"{g}: {E.shape[0]} genes x {E.shape[1]} samples | transform {tr} | usable {int(ok.sum())} events {int(C.OS[ok].sum())} | endpoint {sp['endp']}",flush=True)
