# Reuses the exact functions of exploratory/scripts/e1_hotspot.py
import sys,os,glob; a=sys.argv[1:]; sys.argv=["x"]; sys.path.insert(0,"exploratory/scripts"); from e1_hotspot import *
def mods(h,Z,use):
    o=pd.Series(0,index=use)
    if Z is not None: m=h.create_modules(min_gene_threshold=30,core_only=True,fdr_threshold=.05); m=m[m>0]; o[m.index]=m.astype(int)
    return o
for d in sorted(glob.glob(a[0])):
    n=os.path.basename(d); M=sp.csr_matrix(scipy.io.mmread(d+"/m.mtx")); genes=open(d+"/genes.txt").read().split("\n")[:M.shape[0]]; use=open(d+"/use.txt").read().split("\n"); use=[u for u in use if u]; S=pd.read_csv(d+"/split.csv",dtype={"donor":str}); R0={}; RH={}
    for c in [x for x in S.columns if x.startswith("D")]:
        i=np.where(S[c].values==1)[0]; t=time.time()
        if len(i)<100: print(n,c,"cells",len(i),"skip",flush=True); continue
        C,g,tot,pc,ok=prep(M[:,i],genes,use); dn=S.donor.values[i][ok]
        for nm,R in (("hs",R0),("hsH",RH)):
            try:
                q=pc
                if nm=="hsH" and len(set(dn))>1: np.random.seed(0); q=harmonypy.run_harmony(pc,pd.DataFrame({"donor":dn}),"donor",verbose=False).Z_corr.T
                R[c]=mods(*hs(C,g,tot,q),use)
            except Exception as e: print("FAIL",nm,n,c,repr(e)[:200],flush=True)
        print(n,c,"cells",len(i),"donors",len(set(dn)),round(time.time()-t),"s",flush=True)
    pd.DataFrame(R0).to_csv(d+"/hs.csv",index_label="gene"); pd.DataFrame(RH).to_csv(f"exploratory/confirm/out/{n}_hsH.csv",index_label="gene")
print("HSDONE")
