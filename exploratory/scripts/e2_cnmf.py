# cNMF, one standard run per half. Rules: exploratory/事前記録_探索3案.md
import os,sys,time,warnings,tempfile,shutil; os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",MPLBACKEND="Agg"); warnings.filterwarnings("ignore")
import numpy as np,pandas as pd,scipy.io,scipy.sparse as sp,anndata
from multiprocessing import Process
from cnmf import cNMF
W=int(os.environ.get("SLURM_CPUS_PER_TASK","4"))
def fac(t,i): cNMF(output_dir=t,name="r").factorize(worker_i=i,total_workers=W)
for d in sys.argv[1:]:
    n=os.path.basename(d); M=sp.csr_matrix(scipy.io.mmread(d+"/m.mtx")); genes=np.array(open(d+"/genes.txt").read().split("\n")[:M.shape[0]]); use=open(d+"/use.txt").read().split(); S=pd.read_csv(d+"/split.csv"); R=[]
    for c in [x for x in S.columns if x.startswith("D")]:
        i=np.where(S[c].values==1)[0]; t0=time.time()
        if len(i)<100: print(n,c,"cells",len(i),"skip",flush=True); continue
        t=tempfile.mkdtemp()
        try:
            X=M[:,i].T.tocsr(); k=np.asarray(X.sum(0)).ravel()>0; u=[g for g in use if g in set(genes[k])]; X=X[:,k]; ok=np.asarray(X[:,np.isin(genes[k],u)].sum(1)).ravel()>0; X=X[ok].astype(np.float64)
            anndata.AnnData(X,obs=pd.DataFrame(index=[f"c{j}" for j in range(X.shape[0])]),var=pd.DataFrame(index=genes[k])).write_h5ad(t+"/x.h5ad"); open(t+"/g.txt","w").write("\n".join(u))
            o=cNMF(output_dir=t,name="r"); o.prepare(t+"/x.h5ad",components=[5,7,9,11,13],n_iter=100,seed=14,genes_file=t+"/g.txt"); P=[Process(target=fac,args=(t,j)) for j in range(W)]; [p.start() for p in P]; [p.join() for p in P]
            o.combine(); o.k_selection_plot(close_fig=True); st=np.load(o.paths["k_selection_stats"],allow_pickle=True); st=pd.DataFrame(st["data"],columns=st["columns"]); col="silhouette" if "silhouette" in st else "stability"; K=int(st.loc[st[col].astype(float).idxmax(),"k"]); th=.1
            try: o.consensus(K,density_threshold=th,show_clustering=False,close_clustergram_fig=True); sc=o.load_results(K,th)[1]
            except Exception as e: print("density .1 failed",n,c,repr(e)[:120]); th=.5; o.consensus(K,density_threshold=th,show_clustering=False,close_clustergram_fig=True); sc=o.load_results(K,th)[1]
            z=sc.reindex(u)
            for p in z.columns: R+=[(c,p,g) for g in z[p].dropna().sort_values(ascending=False).index[:100]]
            print(n,c,"cells",len(i),"K",K,"sil",st[col].astype(float).round(2).tolist(),"density",th,round(time.time()-t0),"s",flush=True)
        except Exception as e: print("FAIL cnmf",n,c,repr(e)[:400],flush=True)
        shutil.rmtree(t,ignore_errors=True)
    pd.DataFrame(R,columns=["split","prog","gene"]).to_csv(f"exploratory/out/{n}_cnmf.csv",index=False)
print("ALLDONE")
