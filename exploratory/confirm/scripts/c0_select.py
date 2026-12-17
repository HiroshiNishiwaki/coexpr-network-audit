# Rule-based choice of unused studies from the index only (no expression data seen).
import json,random,re,csv
D=json.load(open('exploratory/confirm/cxg_datasets.json'))
USED="10.1038/s41467-020-16164-1 10.1126/sciadv.aba1983 10.1126/sciadv.aba1972 10.1016/j.cell.2021.08.003 10.1038/s41588-021-00911-1 10.1016/j.cell.2021.04.048 10.1038/s41591-019-0522-3 10.1016/j.ccell.2019.08.007 10.1038/s41593-019-0539-4 10.1016/j.cels.2016.08.011 10.1038/nbt.4042 10.1016/j.cell.2018.09.006 10.1038/s41588-020-0636-z 10.1038/s41588-021-00894-z".lower().split()
def lab(x): return [i['label'] for i in x]
n={};C=[]
def k(t): n[t]=n.get(t,0)+1
for d in D:
    h=[a for a in d['assets'] if a['filetype']=='H5AD']; nd=len([x for x in d['donor_id'] if x not in('pooled','unknown','na')]); txt=(d['collection_name']+' '+(d['title'] or '')).lower()
    if lab(d['organism'])!=['Homo sapiens']: k('not human'); continue
    if d['is_primary_data']!=[True]: k('not all primary'); continue
    if d['suspension_type']!=['cell']: k('not whole cells'); continue
    if any(t['tissue_type']!='tissue' for t in d['tissue']): k('not tissue'); continue
    if not all(re.match(r"10x (3'|5')",a) for a in lab(d['assay'])): k('not 10x'); continue
    if d.get('spatial') or d.get('genetic_perturbation_strategy'): k('spatial/perturb'); continue
    if re.search(r'integrat|meta-analysis|meta analysis|cross-study|harmoni|census|pan-cancer|pan-tissue',txt): k('integrated'); continue
    if re.search(r'fetal|foetal|embryo|prenatal|develop',txt) or any(re.search('fetal|embryonic|Carnegie|week post-fertil|LMP',s) for s in lab(d['development_stage'])): k('fetal'); continue
    doi=(d['collection_doi'] or '').lower()
    if not doi: k('no doi'); continue
    if doi in USED: k('used study'); continue
    if not 8<=nd<=100: k('donors not 8-100'); continue
    if not 15000<=d['primary_cell_count']<=300000: k('cells out of range'); continue
    if not h or h[0]['filesize']>4e9: k('file >4GB'); continue
    C.append(dict(doi=doi,study=d['collection_doi_label'],title=d['title'],id=d['dataset_id'],url=h[0]['url'],gb=round(h[0]['filesize']/1e9,2),donors=nd,cells=d['primary_cell_count'],tissue=lab(d['tissue'])[0],disease='/'.join(lab(d['disease']))[:50]))
print(n); B={}
for c in C:
    if c['doi'] not in B or (c['cells'],c['id'])>(B[c['doi']]['cells'],B[c['doi']]['id']): B[c['doi']]=c
L=[B[x] for x in sorted(B)]; random.Random(20261216).shuffle(L); t={}; O=[]
for c in L:
    if t.get(c['tissue'],0)<2: t[c['tissue']]=t.get(c['tissue'],0)+1; O.append(c)
print(len(C),'datasets',len(L),'studies',len(O),'after max 2 per tissue')
for i,c in enumerate(O): c['order']=i+1; print(i+1,c['study'],'|',c['title'][:45],'|',c['tissue'],'|',c['disease'],'| donors',c['donors'],'cells',c['cells'],c['gb'],'GB')
w=csv.DictWriter(open('exploratory/confirm/selected_order.csv','w'),fieldnames=['order']+[x for x in O[0] if x!='order']); w.writeheader(); w.writerows(O)
