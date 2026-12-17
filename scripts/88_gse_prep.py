# GSE65858: parse the public series matrix + GPL10558 annotation into a gene x sample matrix.
# Rules fixed beforehand in results/check/判定基準_GSE65858検証_計算前.md
import sys,gzip,numpy as np,pandas as pd
SM,AN,OUT=sys.argv[1],sys.argv[2],sys.argv[3]
chars={}; gsm=None
with gzip.open(SM,'rt') as f:
    for ln in f:
        if ln.startswith('!series_matrix_table_begin'): break
        if ln.startswith('!Sample_geo_accession'): gsm=[x.strip('"') for x in ln.rstrip('\n').split('\t')[1:]]
        elif ln.startswith('!Sample_characteristics_ch1'):
            v=[x.strip('"') for x in ln.rstrip('\n').split('\t')[1:]]
            key=v[0].split(':')[0].strip()
            chars.setdefault(key,[x.split(':',1)[1].strip() if ':' in x else '' for x in v])
cl=pd.DataFrame(chars); cl.insert(0,'gsm',gsm)
print('samples',len(cl),'| clinical keys',[c for c in cl.columns][:25],flush=True)
E=pd.read_csv(SM,sep='\t',skiprows=lambda i: False,comment=None,engine='c',
              skipfooter=0,header=0,index_col=0,low_memory=False,
              compression='gzip',skip_blank_lines=True,
              nrows=None,
              **{}) if False else None
# read the expression block explicitly
rows=[]
with gzip.open(SM,'rt') as f:
    it=iter(f)
    for ln in it:
        if ln.startswith('!series_matrix_table_begin'): break
    hdr=next(it).rstrip('\n').split('\t'); hdr=[x.strip('"') for x in hdr]
    for ln in it:
        if ln.startswith('!series_matrix_table_end'): break
        rows.append(ln.rstrip('\n').split('\t'))
E=pd.DataFrame(rows,columns=hdr).set_index(hdr[0])
E.index=[i.strip('"') for i in E.index]
E=E.apply(pd.to_numeric,errors='coerce')
print('probes',E.shape[0],'cols',E.shape[1],'| max value',round(float(np.nanmax(E.values)),2),flush=True)
assert list(E.columns)==list(cl.gsm), 'sample order mismatch'
# log2 only if the values are not already on a log scale
if np.nanmax(E.values)>50:
    E=np.log2(E.clip(lower=0)+1); print('applied log2(x+1)',flush=True)
else: print('values already log-scale: no transform',flush=True)
# probe -> gene symbol
with gzip.open(AN,'rt') as f:
    for n,ln in enumerate(f):
        if ln.startswith('ID\t'): skip=n; break
A=pd.read_csv(AN,sep='\t',skiprows=skip,low_memory=False,compression='gzip')
A=A[['ID','Gene symbol']].dropna()
A=A[~A['Gene symbol'].astype(str).str.contains('///')]
A=A[A['Gene symbol'].astype(str).str.len()>0]
m=dict(zip(A.ID,A['Gene symbol']))
sym=pd.Series([m.get(i) for i in E.index],index=E.index)
E=E[sym.notna().values]; sym=sym[sym.notna()]
print('probes with a unique symbol',len(E),flush=True)
# collapse: for each symbol keep the probe with the highest mean expression (MaxMean)
mu=E.mean(axis=1)
keep=mu.groupby(sym.values).idxmax()
E=E.loc[keep.values]; E.index=keep.index
E=E[~E.index.duplicated()]
E=E.dropna(how='any')
print('genes after collapse',E.shape[0],flush=True)
E.index.name='gene'
pd.DataFrame({'gene':E.index}).to_csv(OUT+'/genes.csv',index=False)
cl.to_csv(OUT+'/samples.csv',index=False)
E.to_numpy('f4').T.tofile(OUT+'/expr.f4')   # samples-major, like the TCGA/CPTAC files
print('written',OUT,flush=True)
