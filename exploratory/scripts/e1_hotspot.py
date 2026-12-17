# hsL (Leiden on Hotspot Z) and hsH (Harmony space). Rules: exploratory/事前記録_探索3案.md
import sys,os,time,warnings,collections; warnings.filterwarnings("ignore")
import numpy as np,pandas as pd,scipy.io,scipy.sparse as sp,anndata,hotspot,harmonypy,igraph,leidenalg
def prep(M,genes,use):
    tot=np.asarray(M.sum(0)).ravel(); ok=tot>0; M=M[:,ok]; tot=tot[ok]; L=M.multiply(1e4/tot).tocsr(); L.data=np.log1p(L.data)
    mu=np.asarray(L.mean(1)).ravel(); v=np.asarray(L.multiply(L).mean(1)).ravel()-mu**2; top=np.argsort(-v)[:3000]; X=L[top].toarray().T; X-=X.mean(0); s=X.std(0); X/=np.where(s>0,s,1); X=np.clip(X,-10,10)
    U,S,_=np.linalg.svd(X,full_matrices=False); g=pd.Index(genes).get_indexer(use); C=M[g].T.tocsc(); k=np.asarray((C>0).sum(0)).ravel()>0; return C[:,k].astype(float),np.array(use)[k],tot,U[:,:30]*S[:30],ok
def hs(C,g,tot,pc):
    a=anndata.AnnData(C,obs=pd.DataFrame({"tot":tot},index=[str(i) for i in range(len(tot))]),var=pd.DataFrame(index=g)); a.obsm["pc"]=pc
    h=hotspot.Hotspot(a,model="danb",latent_obsm_key="pc",umi_counts_obs_key="tot"); h.create_knn_graph(weighted_graph=False,n_neighbors=30); r=h.compute_autocorrelations(jobs=4); sg=r.index[r.FDR<.05]
    if len(sg)<60: return h,None
    h.compute_local_correlations(sg,jobs=4); return h,h.local_correlation_z
def lei(Z):
    A=Z.values.copy(); np.fill_diagonal(A,-np.inf); E={}
    for i in range(len(A)):
        for j in np.argsort(-A[i],kind="stable")[:20]:
            if A[i,j]>0: E[(min(i,j),max(i,j))]=A[i,j]
    g=igraph.Graph(n=len(A),edges=list(E)); l=np.array(leidenalg.find_partition(g,leidenalg.RBConfigurationVertexPartition,weights=list(E.values()),resolution_parameter=1,seed=20261216,n_iterations=10).membership)+1
    c=collections.Counter(l); return pd.Series([x if c[x]>=30 else 0 for x in l],index=Z.index)
for d in sys.argv[1:]:
    n=os.path.basename(d); M=sp.csr_matrix(scipy.io.mmread(d+"/m.mtx")); genes=open(d+"/genes.txt").read().split("\n")[:M.shape[0]]; use=open(d+"/use.txt").read().split(); S=pd.read_csv(d+"/split.csv",dtype={"donor":str}); RL={}; RH={}
    for c in [x for x in S.columns if x.startswith("D")]:
        i=np.where(S[c].values==1)[0]; t=time.time()
        if len(i)<100: print(n,c,"cells",len(i),"skip",flush=True); continue
        C,g,tot,pc,ok=prep(M[:,i],genes,use); dn=S.donor.values[i][ok]
        try:
            h,Z=hs(C,g,tot,pc); o=pd.Series(0,index=use)
            if Z is not None: l=lei(Z); o[l.index]=l.values
            RL[c]=o
        except Exception as e: print("FAIL hsL",n,c,repr(e)[:200],flush=True)
        try:
            q=pc
            if len(set(dn))>1: np.random.seed(0); q=harmonypy.run_harmony(pc,pd.DataFrame({"donor":dn}),"donor",verbose=False).Z_corr.T
            h,Z=hs(C,g,tot,q); o=pd.Series(0,index=use)
            if Z is not None: m=h.create_modules(min_gene_threshold=30,core_only=True,fdr_threshold=.05); m=m[m>0]; o[m.index]=m.astype(int)
            RH[c]=o
        except Exception as e: print("FAIL hsH",n,c,repr(e)[:200],flush=True)
        print(n,c,"cells",len(i),"donors",len(set(dn)),"hsL",RL[c].nunique()-1 if c in RL else None,"hsH",RH[c].nunique()-1 if c in RH else None,round(time.time()-t),"s",flush=True)
    pd.DataFrame(RL).to_csv(f"exploratory/out/{n}_hsL.csv",index_label="gene"); pd.DataFrame(RH).to_csv(f"exploratory/out/{n}_hsH.csv",index_label="gene")
print("ALLDONE")
