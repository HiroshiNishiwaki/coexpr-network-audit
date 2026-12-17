# Hotspot, standard settings, on each donor split. Rules: 判定基準_pseudobulkとHotspot_計算前.md
import sys,os,time,warnings; warnings.filterwarnings("ignore")
import numpy as np,pandas as pd,scipy.io,scipy.sparse as sp,anndata,hotspot
def run(M,genes,use):
    tot=np.asarray(M.sum(0)).ravel(); ok=tot>0; M=M[:,ok]; tot=tot[ok]; L=M.multiply(1e4/tot).tocsr(); L.data=np.log1p(L.data)
    mu=np.asarray(L.mean(1)).ravel(); v=np.asarray(L.multiply(L).mean(1)).ravel()-mu**2; top=np.argsort(-v)[:3000]; X=L[top].toarray().T; X-=X.mean(0); s=X.std(0); X/=np.where(s>0,s,1); X=np.clip(X,-10,10)
    U,S,_=np.linalg.svd(X,full_matrices=False); pc=U[:,:30]*S[:30]
    g=pd.Index(genes).get_indexer(use); C=M[g].T.tocsc(); k=np.asarray((C>0).sum(0)).ravel()>0; a=anndata.AnnData(C[:,k].astype(float),obs=pd.DataFrame({"tot":tot},index=[str(i) for i in range(len(tot))]),var=pd.DataFrame(index=np.array(use)[k])); a.obsm["pc"]=pc
    h=hotspot.Hotspot(a,model="danb",latent_obsm_key="pc",umi_counts_obs_key="tot"); h.create_knn_graph(weighted_graph=False,n_neighbors=30); r=h.compute_autocorrelations(jobs=4); sg=r.index[r.FDR<.05]
    if len(sg)<60: return pd.Series(0,index=use),len(sg)
    h.compute_local_correlations(sg,jobs=4); m=h.create_modules(min_gene_threshold=30,core_only=True,fdr_threshold=.05); o=pd.Series(0,index=use); m=m[m>0]; o[m.index]=m.astype(int); return o,len(sg)
if __name__=="__main__":
    for d in sys.argv[1:]:
        M=sp.csr_matrix(scipy.io.mmread(d+"/m.mtx")); genes=open(d+"/genes.txt").read().split("\n")[:M.shape[0]]; use=open(d+"/use.txt").read().split(); S=pd.read_csv(d+"/split.csv"); R={}
        for c in S.columns[1:]:
            i=np.where(S[c].values==1)[0]; t=time.time()
            if len(i)<100: print(os.path.basename(d),c,"cells",len(i),"skip",flush=True); continue
            try: R[c],n=run(M[:,i],genes,use); print(os.path.basename(d),c,"cells",len(i),"sig",n,"modules",R[c].max(),"in modules",(R[c]>0).sum(),round(time.time()-t),"s",flush=True)
            except Exception as e: print("FAIL",d,c,repr(e)[:300],flush=True)
        pd.DataFrame(R).to_csv(d+"/hs.csv",index_label="gene")
    print("ALLDONE")
