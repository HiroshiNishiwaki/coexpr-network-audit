import json,urllib.request,pandas as pd
f={"op":"and","content":[{"op":"=","content":{"field":"cases.project.program.name","value":"TCGA"}},{"op":"=","content":{"field":"data_type","value":"Gene Expression Quantification"}},{"op":"=","content":{"field":"analysis.workflow_type","value":"STAR - Counts"}},{"op":"=","content":{"field":"access","value":"open"}}]}
b={"filters":f,"fields":"file_id,file_name,file_size,md5sum,cases.submitter_id,cases.project.project_id,cases.samples.submitter_id,cases.samples.sample_type,cases.samples.portions.analytes.aliquots.submitter_id","size":20000,"format":"JSON"}
r=urllib.request.Request('https://api.gdc.cancer.gov/files',json.dumps(b).encode(),{'Content-Type':'application/json'})
h=json.load(urllib.request.urlopen(r,timeout=300))['data']['hits']; o=[]
for x in h:
  c=x['cases'][0]; s=c['samples'][0]; a=[q['submitter_id'] for p in s.get('portions',[]) for n in p.get('analytes',[]) for q in n.get('aliquots',[])]
  o.append((x['file_id'],x['file_name'],x['file_size'],x['md5sum'],c['project']['project_id'][5:],c['submitter_id'],s['submitter_id'],s['sample_type'],a[0] if a else ''))
d=pd.DataFrame(o,columns='id name size md5 type pat sample stype aliquot'.split()); d.to_csv('data/star_all.csv',index=False)
p=d[d.stype.isin(['Primary Tumor'])|((d.type=='LAML')&d.stype.str.startswith('Primary Blood'))]
print(len(d),len(p),p.pat.nunique(),p['size'].sum()/1e9); print(p.groupby('type').agg(files=('id','size'),pats=('pat','nunique')).T.to_string())
p.sort_values(['type','pat','sample','aliquot']).to_csv('data/star_primary.csv',index=False)
