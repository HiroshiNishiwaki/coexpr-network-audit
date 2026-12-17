# download STAR files in batches (in memory), verify md5, keep tpm_unstranded only
import sys,json,io,tarfile,hashlib,time,urllib.request,numpy as np,pandas as pd,os
from concurrent.futures import ThreadPoolExecutor
D='./data/'
al=pd.read_csv(D+'cptac/manifest.csv')
types=sys.argv[1:] or ['HNSCC']+[t for t in sorted(al.type.unique()) if t!='HNSCC']
def get(b):
  ids=list(b.id)
  for k in range(15):
    try:
      r=urllib.request.Request('https://api.gdc.cancer.gov/data',json.dumps({'ids':ids}).encode(),{'Content-Type':'application/json'})
      t=tarfile.open(fileobj=io.BytesIO(urllib.request.urlopen(r,timeout=600).read())); out={}
      md=dict(zip(b.id,b.md5))
      for m in t.getmembers():
        i=m.name.split('/')[0]
        if i not in md or not m.isfile(): continue
        raw=t.extractfile(m).read()
        if hashlib.md5(raw).hexdigest()!=md[i]: raise IOError('md5 '+i)
        x=pd.read_csv(io.BytesIO(raw),sep='\t',comment='#',usecols=['gene_id','gene_name','gene_type','tpm_unstranded']); out[i]=x[x.gene_id.str.startswith('ENSG')].reset_index(drop=True)
      if set(out)!=set(ids): raise IOError(f'{len(out)} of {len(ids)}')
      g=out[ids[0]].gene_id
      assert all(o.gene_id.equals(g) for o in out.values())
      return out[ids[0]].iloc[:,:3],np.stack([out[i].tpm_unstranded.to_numpy('f4') for i in ids])
    except AssertionError: raise
    except Exception as e: print('retry',k,e,flush=True); time.sleep(5*(k+1))
  raise SystemExit('download failed')
for t in types:
  if os.path.exists(D+f'cptac/{t}.samples.csv'): continue
  d=al[al.type==t].reset_index(drop=True); t0=time.time()
  with ThreadPoolExecutor(4) as ex: R=list(ex.map(get,[d.iloc[j] for j in np.array_split(np.arange(len(d)),-(-len(d)//25))]))
  g=R[0][0]; assert all(r[0].gene_id.equals(g.gene_id) for r in R)
  np.concatenate([r[1] for r in R]).tofile(D+f'cptac/{t}.f4'); g.to_csv(D+f'cptac/{t}.genes.csv',index=False); d.to_csv(D+f'cptac/{t}.samples.csv',index=False)
  print(t,len(d),len(g),round(time.time()-t0),'s',flush=True)
