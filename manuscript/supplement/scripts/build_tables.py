"""Supplementary Tables 1-9 from saved results. Writes one CSV per table part and one workbook."""
import sys,csv,os,math,collections as C
HERE=os.path.dirname(os.path.abspath(__file__)); SUP=os.path.dirname(HERE); sys.path[:0]=[HERE,os.path.join(os.path.dirname(SUP),"figures","scripts")]
from fig4_calc import rd,compare,R1,RF,RE,RP,ROOT,fl
import t4_content as T4
from openpyxl import Workbook
from openpyxl.styles import Font,Alignment,PatternFill,Border,Side
r3=lambda x: None if x is None or (isinstance(x,float) and not math.isfinite(x)) else round(x,3)
S={}                                                          # sheet -> (title, notes, [(part title, header, rows)])
# ---- Table 1
Y=rd("results/pmc_trend/by_year.csv"); L=[r for r in rd("results/pmc/classified150.csv") if not r["exclude"]]; TY=rd("results/pmc_trend/type_reading_labels.csv"); n=len(L); assert n==145 and sum(int(r["papers"]) for r in Y)==8497
B=rd("manuscript/figures/source_data/fig1b.csv"); cnt=C.Counter((r["period"],r["group"],r["label"]) for r in TY); pk={"2015–18":"2015-18","2019–21":"2019-21","2022–25":"2022-25"}; A=rd("results/pmc_trend/all.csv"); per=lambda y: "2015-18" if y<=2018 else "2019-21" if y<=2021 else "2022-25"; au=C.Counter(per(int(r["year"])) for r in A if r["ty_rep"]=="TRUE")
NW={"2015-18":82,"2019-21":321,"2022-25":948}; assert sum(NW.values())==1351   # n- of the correction (scripts/pmc_type_corrected.py)
p1=[[b["period"],int(b["articles"]),au[pk[b["period"]]],NW[pk[b["period"]]],sum(cnt[pk[b["period"]],"auto",l] for l in("strict","general_only")),cnt[pk[b["period"]],"auto","strict"],sum(cnt[pk[b["period"]],"NR",l] for l in("strict","broad_only","none")),cnt[pk[b["period"]],"NR","strict"],cnt[pk[b["period"]],"NR","broad_only"],*(float(b[k]) for k in("reported_pct_strict","strict_low","strict_high","reported_pct_broad","broad_low","broad_high"))] for b in B]
assert sum(r[2] for r in p1)==307 and sum(r[3] for r in p1)==1351 and sum(r[4] for r in p1)==60 and sum(r[6] for r in p1)==120
ty=C.Counter(r["netype"] for r in L); mc=C.Counter(r["mch"] for r in L); num=sorted(float(r["power"]) for r in L if r["power"] not in("NA","")); q=lambda k: round(100*k/n,1)
p3=[["Articles read in full",150,None],["Excluded (single-cell data)",5,None],["Articles analysed",n,100.0],["Soft-threshold power stated",len(num),q(len(num))],["Network type stated",n-ty["NR"],q(n-ty["NR"])]]+[[f"  {k}",ty[k],q(ty[k])] for k in("signed","unsigned","hybrid")]+[["mergeCutHeight stated",n-mc["NA"],q(n-mc["NA"])],["  0.25 (the value used in this study)",mc["0.25"],q(mc["0.25"])],["Both power and network type stated",sum(r["power"] not in("NA","") and r["netype"]!="NR" for r in L),q(sum(r["power"] not in("NA","") and r["netype"]!="NR" for r in L))]]
S["S1"]=("Supplementary Table 1 | Reporting of WGCNA settings in open-access articles, 2015-2025.",["Open-access articles in PubMed Central whose title or abstract names WGCNA. Counts only; no article is named.","Part A gives the corrected rates used in Fig. 1b. Corrected rate = [type found x (confirmed / read) + no type found with the words x (stated / read)] / articles; articles without the words count as not stating the type. Part B gives uncorrected output of the automated extractor. The extractor found only 37-42% of stated network types, so the type column of Part B must not be read as a reporting rate.","The reader was a single AI reader who was not blind to the period."],
 [("A. Network type, corrected by reading samples",["Period","Articles","Extractor: type found","Extractor: no type found, but the text uses signed or unsigned","Sample read (type found)","of these, confirmed","Sample read (no type found)","of these, network type stated","of these, only TOM or correlation type stated","Reported, network type (%)","95% low","95% high","Reported, any type (%)","95% low ","95% high "],p1),
  ("B. Automated extraction by year, uncorrected (% of articles)",["Year","Articles","Network type","mergeCutHeight","pickSoftThreshold named"],[[r["year"],int(r["papers"]),float(r["type"]),float(r["mch"]),float(r["pst"])] for r in Y]),
  ("C. Articles read in full (2023-2025)",["Item","Articles","% of 145"],p3)])
# ---- Table 2
tis={"ACC":"Adrenocortical carcinoma","BLCA":"Bladder","BRCA":"Breast","CESC":"Cervix","CHOL":"Bile duct","COAD":"Colon","DLBC":"Diffuse large B-cell lymphoma","ESCA":"Oesophagus","GBM":"Glioblastoma","HNSC":"Head and neck","KICH":"Kidney chromophobe","KIRC":"Kidney clear cell","KIRP":"Kidney papillary","LAML":"Acute myeloid leukaemia","LGG":"Lower-grade glioma","LIHC":"Liver","LUAD":"Lung adenocarcinoma","LUSC":"Lung squamous cell","MESO":"Mesothelioma","OV":"Ovary","PAAD":"Pancreas","PCPG":"Phaeochromocytoma and paraganglioma","PRAD":"Prostate","READ":"Rectum","SARC":"Sarcoma","SKCM":"Melanoma","STAD":"Stomach","TGCT":"Testis","THCA":"Thyroid","THYM":"Thymoma","UCEC":"Endometrium","UCS":"Uterine carcinosarcoma","UVM":"Uveal melanoma",
 "GSE117973":"Head and neck cancer","GSE41613":"Oral cancer","GSE65858":"Head and neck cancer","GSE39582":"Colon cancer","GSE84437":"Stomach cancer","GSE68465":"Lung adenocarcinoma","GSE37642-GPL96":"Acute myeloid leukaemia","GSE87211":"Rectal cancer","GSE20685":"Breast cancer","GSE30219":"Lung cancer","GSE44001":"Cervical cancer","GSE2658":"Multiple myeloma","GSE10846":"Diffuse large B-cell lymphoma","GSE32894":"Bladder cancer","GSE21653":"Breast cancer","GSE193677":"Inflammatory bowel disease, intestine","GSE141910":"Heart failure, left ventricle","GSE205672":"Sepsis, blood cells"}
e51=sorted({(r["src"],r["cohort"],int(r["N"])) for r in rd("results/estimators/real51.csv")},key=lambda x:(["TCGA","GEO_ext","non_cancer"].index(x[0]),x[1])); assert len(e51)==51
chip={r["ds"] for r in rd("results/truth/units.csv") if r["src"]=="bulk" and r["truth"]=="chip"}
p=[[c,tis[c],"TCGA" if s=="TCGA" else "GEO",N,"yes" if c in chip else "no"] for s,c,N in e51]; assert sum(x[4]=="yes" for x in p)==51
G=[r for r in rd("results/truth/test.csv") if r["src"]=="bulk" and r["me"]=="single" and r["truth"]=="chip"]; GP=[r for r in rd("results/truth/test.csv") if r["src"]=="bulk" and r["me"]=="single" and r["truth"]=="perturb"]; gc={r["ds"] for r in G}; assert len(GP)==20
g2=[[r["ds"],int(r["N"]),"yes" if r["ds"] in gc else "no"] for r in GP]
dsn={"GSE123813":("Yost et al., Nat Med 2019 (PMID 31359002)","Tumour T and B cells","Basal cell carcinoma, before and after anti-PD-1","11"),
 "GSE125449":("Ma et al., Cancer Cell 2019 (PMID 31588021)","Liver","Hepatocellular carcinoma and intrahepatic cholangiocarcinoma (set 1)","12"),
 "GSE131907":("Kim et al., Nat Commun 2020 (PMID 32385277)","Lung, lymph node, brain metastasis, pleural effusion","Lung adenocarcinoma; includes normal lung and lymph node","44"),
 "GSE135893":("Habermann et al., Sci Adv 2020 (PMID 32832598)","Lung","Pulmonary fibrosis (20) and control lungs (10)","30"),
 "GSE136831":("Adams et al., Sci Adv 2020 (PMID 32832599)","Lung","Idiopathic pulmonary fibrosis, COPD and control lungs","78"),
 "GSE138852":("Grubman et al., Nat Neurosci 2019 (PMID 31768052)","Entorhinal cortex (single nuclei)","Alzheimer's disease and control","6 pools of 2 donors (12 donors)"),
 "GSE164378":("Hao et al., Cell 2021 (PMID 34062119)","Peripheral blood mononuclear cells","Volunteers in an HIV vaccine trial, before and 3 and 7 days after vaccination (3' data)","8"),
 "GSE176078":("Wu et al., Nat Genet 2021 (PMID 34493872)","Breast","Primary breast cancer","26"),
 "GSE178341":("Pelka et al., Cell 2021 (PMID 34450029)","Colon and rectum","Colorectal cancer (MMRd and MMRp) and adjacent normal tissue","62"),
 "GSE96583":("Kang et al., Nat Biotechnol 2018 (PMID 29227470)","Peripheral blood mononuclear cells","Systemic lupus erythematosus; IFN-beta stimulated and unstimulated cells (batch 2)","8"),
 "GSE84133":("Baron et al., Cell Syst 2016 (PMID 27667365)","Pancreatic islets","Three donors without and one with type 2 diabetes","4")}
fin=C.OrderedDict(); [fin.setdefault(r["ds"],C.OrderedDict()).setdefault(r["ct"],int(r["ndon"])) for r in RF if r["me"]=="base" and r["axis"]=="A" and r["truth"]=="chip"]
V=C.Counter(r["ds"] for r in rd("results/truth/variance.csv") if fl(r["sd2"])==fl(r["sd2"])); pbd={r["ds"] for r in RP}
g3=[[d,*dsn[d][:3],dsn[d][3],len(x),"; ".join(x),f"{min(x.values())}-{max(x.values())}" if min(x.values())<max(x.values()) else str(min(x.values())),"yes" if d in pbd else "no"] for d,x in fin.items()]; assert sum(x[5] for x in g3)==59 and len(g3)==11
S["S8"]=("Supplementary Table 8 | Data sets and their roles.",["All data are public. Twenty further single-cell data sets used once for independent confirmation are listed in Supplementary Table 5.","Development data were used to choose methods or had been examined before; a result on them is not independent evidence. GTEx tissues share donors, so the 20 tissues are not independent of each other.","GSE84133 had first been left out because of a download error, not because of the selection rule; it was added later as unused data for Fig. 3 and used for development afterwards.","Single-cell cell types ranked 4-6 in size, and GSE84133, were unused when Leiden was scored once (Table S2, A5). All 59 cell types were development data from then on.","Part D: study, tissue and condition were checked against the GEO series and sample records and PubMed (17 December 2026). Donors were taken from the authors' metadata; for GSE131907 they are the patient identifiers of the GEO sample records (44 patients; Table S2, A19).","GSE138852: nuclei were deposited as six pools of two donors each (AD1-AD2 to Ct5-Ct6), with no donor label within a pool; pools were treated as donors, so donor splits assign whole pools. GSE164378: the three time points of each volunteer, and GSE96583: the stimulated and unstimulated cells of each patient, were pooled and assigned together.","Of the 59 cell types, 54 had both donor halves usable (at least 40 pooled metacells in each half) in at least one donor split and enter Fig. 4. Five did not in any split, because one donor held most cells (GSE123813 B_cells_1, GSE125449 B cell) or a half had too few cells (GSE125449 CAF and Malignant cell, GSE138852 neuron). Of the 54, five are averages of fewer than three donor splits (two splits: GSE125449 T cell, GSE138852 OPC, GSE123813 CD8_ex_T_cells; one split: GSE125449 TEC, GSE123813 CD8_act_T_cells)."],
 [("A. Roles",["Group","Data sets","Role","Figures"],[["Bulk cohorts (TCGA, GEO)",51,"Development; effect of settings","1-3"],["GTEx v8 tissues",20,"Evaluation, scored once for Leiden; equal-number test afterwards","3"],["Single-cell data sets",11,"Development; 59 cell types","1, 2, 4, 5b, 6"],["CELLxGENE data sets",20,"Independent confirmation, scored once","5"],["Published bulk studies re-analysed",4,"Description only (studies not named)","S3"]]),
  ("B. Bulk cohorts",["Cohort","Tissue or disease","Source","Samples","Used with ChIP-seq benchmark"],p),("C. GTEx v8 tissues",["Tissue","Samples","Used with ChIP-seq benchmark"],g2),
  ("D. Single-cell data sets (at most 3,000 cells per cell type)",["GEO accession","Study","Tissue","Disease or condition","Donors in the cells analysed","Cell types","Cell types analysed (authors' labels)","Donors with at least 50 cells, range over cell types","Used for pseudobulk (at least 15 donors per half)"],g3)])
# ---- Table 3
K={r["alternative"].rstrip("*"):r for r in rd("manuscript/figures/source_data/fig4c_summary.csv")}; LD="Leiden on a graph of the 20 most correlated neighbours, positive correlations as weights"
W="Pooled metacells, signed network, powers 7/9/11, Dynamic Tree Cut at fixed height 0.995, mergeCutHeight 0.25"; D3="donor halves, 3 splits"; D2="donor halves, 2 splits"
DEF=[ # order, stage, label in Fig. 4c, code, rows, ratio columns, definition, settings
(1,"First round","Leiden","leiden",None,"Tree replaced by community detection",LD+"; resolutions 0.75/1/1.5. Repeated in the final comparison, which supplies the value in Fig. 4c"),
(1,"First round","Majority of three β values, tree","voteW",R1,"Keep factors significant in at least 2 of 3 settings","Powers 7/9/11. Applies to the list of factors, so only the ratio for significant factors exists"),
(1,"First round","Majority of three resolutions, Leiden","voteL",R1,"As above, with Leiden","Resolutions 0.75/1/1.5. Only the ratio for significant factors exists"),
(1,"First round","Consensus of resampled networks, tree","ensW",R1,"Ten networks from 80% of metacells; genes joined by how often they share a module","Average linkage on co-membership frequency, cut at 0.5"),
(1,"First round","Consensus of resampled networks, Leiden","ensL",R1,"As above, with Leiden on the frequency graph","Same resamples"),
(1,"First round","Rank correlation, Leiden","rankL",R1,"Spearman instead of Pearson correlation","Leiden, resolutions 0.75/1/1.5"),
(1,"First round","Leiden, most reproducible resolution","stabL",R1,"Resolution chosen by agreement between resamples","Chosen separately in each network"),
(1,"First round","Non-overlapping metacells, tree","disjW",R1,"Sums of about 20 cells, no cell used twice","Tree as in the default"),
(1,"First round","Non-overlapping metacells, Leiden","disjL",R1,"As above, with Leiden","Resolutions 0.75/1/1.5"),
(2,"Final comparison","Within-donor metacells, tree","donW",RF,"Metacells built inside each donor","Donors with at least 50 cells, k = 25, at most 10 shared cells"),
(2,"Final comparison","Within-donor metacells, Leiden","donL",RF,"As above, with Leiden. Named beforehand as the main candidate","Resolutions 0.75/1/1.5"),
(2,"Final comparison","Within-donor, donor means removed, Leiden","donC",RF,"As above, after subtracting each donor's mean","Resolutions 0.75/1/1.5"),
(2,"Final comparison","Within-donor, consensus, Leiden","donE",RF,"Consensus over 5 resamples (80%) and 3 resolutions","Resolution sets 0.5/0.75/1, 0.75/1/1.5 and 1/1.5/2"),
(2,"Final comparison","Within-donor, Leiden, matched module number","donLm",RF,"Resolution chosen to match the default's number of modules","Check on module number"),
(3,"Other frameworks","Hotspot","hs",RE,"Local correlation between neighbouring cells","Hotspot 1.1.3, depth-adjusted negative binomial, 30 principal components, 30 neighbours, FDR 0.05, at least 30 genes"),
(3,"Other frameworks","Pseudobulk WGCNA (4 data sets)","pb",RP,"All cells of a donor summed","Donors with at least 20 cells; at least 15 donors per half; power from the WGCNA FAQ for the sample size"),
(4,"Exploratory","Hotspot + Leiden","hsL",RE,"Hotspot scores clustered by Leiden","20 neighbours, resolution 1, at least 30 genes"),
(4,"Exploratory","Hotspot + Harmony","hsH",RE,"Donor differences removed before Hotspot","Harmony (harmonypy 0.0.10, defaults, donor as batch) on 30 components within each half"),
(4,"Exploratory","cNMF","cnmf",RE,"Consensus non-negative matrix factorization; a gene may belong to several programs","cNMF 1.7.1, K = 5/7/9/11/13 with 100 runs each, K by stability; top 100 genes per program")]
rows=[]
for i,(o,st,lab,code,R,d,se) in enumerate(DEF,1):
    if code=="leiden": x=compare([r for r in RF if r["axis"]=="D"],"poolL","base","sig","top20")["chip"]
    elif R is R1: x=compare(R1,code,"single","D","D20")["chip"]
    else: x=compare([r for r in R if (r["axis"]=="D" if R is not RE else r["test"]==code)],code,"base","sig","top20")["chip"]
    k=K[lab]; assert abs(x["ratio"]-float(k["ratio"]))<1e-9,(code,x,k)
    rows.append([i,st,lab,d,se,D2 if R is R1 else D3,int(k["n_significant"]),int(k["n_top20"]) or None,r3(x["sig"]),r3(x["top"]),r3(x["ratio"]),r3(fl(k["ci_low"])),r3(fl(k["ci_high"])),round(fl(k["net_change_chip"]),1),round(fl(k["net_change_perturb"]),1),k["meets_threshold"],"no (after all 16 had failed)" if o==4 else "yes"])
assert len(rows)==19 and sum(r[15]=="yes" for r in rows)==1
x=compare(R1,"leiden","single","D","D20"); ax=[]
for a,t in(("A","Settings (3 levels)"),("D","Donor halves (3 splits)"),("N75","75% of cells (2 draws)"),("N50","50% of cells (2 draws)"),("N25","25% of cells (2 draws)")):
    for m,l in(("poolL","Leiden"),("donW","Within-donor metacells, tree"),("donL","Within-donor metacells, Leiden"),("donC","Within-donor, donor means removed, Leiden"),("donE","Within-donor, consensus, Leiden"),("donLm","Within-donor, Leiden, matched module number")):
        if a=="A" and m=="donLm": continue                 # not defined beforehand: matching fixes the resolution
        z=compare([r for r in RF if r["axis"]==a],m,"base","sig","top20"); c,pe=z["chip"],z["perturb"]; ok=c["ratio"]<=.85 and c["dnet"]>=0 and pe["dnet"]>=0
        ax.append([t,l,c["nds"],r3(c["ratio"]),round(c["dnet"],1),round(pe["dnet"],1),"yes" if ok else "no"])
S["S4"]=("Supplementary Table 4 | All 19 alternatives tested in single-cell data.",["Default: "+W+".","Ratio: turnover between donor halves relative to the default on the same cell types and splits; ChIP-seq benchmark; median over data sets. Mean ratio = mean of the ratios for significant and for the 20 top-ranked factors.","Threshold, fixed before the calculation: mean ratio <= 0.85 and change in net recovery >= 0 for both benchmarks. 95% intervals resample data sets.","Numbers 1-9, 10-14, 15-16 and 17-19 were each defined together; order within a stage carries no meaning. The three exploratory alternatives were added after all 16 earlier ones had failed, so one narrow pass among 19 may be due to chance.",f"In round 1 Leiden had a mean ratio of {x['chip']['ratio']:.3f} (2 splits); Part A shows the final comparison (3 splits).","All data in this table are development data. Independent confirmation: Fig. 5 and Supplementary Table 5."],
 [("A. Donor halves",["No.","Stage","Alternative","Change from the default","Settings","Splits","Data sets, significant factors","Data sets, top 20","Ratio, significant factors","Ratio, top 20","Mean ratio","95% low","95% high","Change in net recovery, ChIP-seq","Change in net recovery, perturbation","Meets threshold","Defined before any result of its stage"],[r[:16]+["yes"+("; added after the first 16 had failed" if r[1]=="Exploratory" else "; added after the first 14 had failed" if r[1]=="Other frameworks" else "")] for r in rows]),
  ("B. Final comparison, all sources of variation",["Source of variation","Alternative","Data sets","Mean ratio","Change in net recovery, ChIP-seq","Change in net recovery, perturbation","Meets threshold"],ax)])
# ---- Table 4
miss=[r for r in T4.USED if r[6].lower().startswith("prediction wrong") or "note on complete linkage wrong" in r[6]]; nu=len({r[0] for r in T4.USED}); assert nu==22 and len(T4.UNUSED)==26
S["S2"]=("Supplementary Table 2 | Records written before calculation, their outcomes and wrong predictions.",[f"Forty-eight records were written between 15 and 17 December 2026: {nu} support this paper (Part A) and {len(T4.UNUSED)} belong to other questions of the same project and are not used in it (Part B). All are listed so that readers can see what was tried.","P values in Part B are those reported in each record; they were not recomputed for this paper.","Each criterion was written to a local file before the calculation it governs. The files were not deposited in a public registry, so their dates cannot be verified independently. Checksums of programs, data order and rule were stored only for record A12.","Records were amended when problems were found; amendments are marked in the files. Several records use the same data, so the tests are not independent."],
 [("A. Records used in this paper",["Record","File","Question","Criterion fixed beforehand","Prediction written beforehand","Outcome","Verdict","Where used"],[[a,f+("_計算前" if a not in("A10","A11","A20","A21","A22") else "")+".md",*[x or "None" for x in rest]] for a,f,*rest in T4.USED]),
  ("B. Records not used in this paper",["Record","File","Question","Outcome","Verdict","Wrong prediction"],[[a,f+"_計算前.md",q_,o,v,w or "None recorded"] for a,f,q_,o,v,w in T4.UNUSED]),
  ("C. Wrong predictions in one place",["Record","Question","Used in this paper","What was expected","What was found"],[[r[0],r[2],"yes",r[4],r[5]] for r in miss]+[[r[0],r[2],"no",T4.EXPECT[r[0]],r[3]] for r in T4.UNUSED if r[5]])])
for a,f,*_ in T4.USED+T4.UNUSED:
    d={"A10":"exploratory/","A11":"exploratory/","A12":"exploratory/confirm/","A15":"exploratory/","A20":"exploratory/","A21":"exploratory/","A22":"exploratory/"}.get(a,"results/check/"); assert os.path.exists(f"{ROOT}/{d}{f}{'' if a in('A10','A11','A15','A20','A21','A22') else '_計算前'}.md"),f
# ---- Table 5
O=rd("exploratory/confirm/selected_order.csv"); assert len(O)==44; SC=rd("exploratory/confirm/results/scores.csv"); c5={r["dataset"]:r for r in rd("manuscript/figures/source_data/fig5c.csv")}; cts=C.defaultdict(list); [cts[r["ds"]].append(r["ct"]) for r in SC if r["ct"] not in cts[r["ds"]]]; assert sum(map(len,cts.values()))==58
BD={r["ds"]:r for r in rd("exploratory/confirm/results/by_dataset.csv") if r["test"]=="hsH" and r["me"]=="hsH" and r["truth"]=="chip"}; BP={r["ds"]:r for r in rd("exploratory/confirm/results/by_dataset.csv") if r["test"]=="hsH" and r["me"]=="hsH" and r["truth"]=="perturb"}
q5=[]
for r in O:
    i=int(r["order"]); c=f"C{i:02d}"; u=i<=20
    q5.append([i,"scored" if u else "reserve, not used" if i<=24 else "not reached",r["study"],r["doi"],r["id"],r["tissue"],r["disease"].replace("/","; "),int(r["donors"]),int(r["cells"]),"; ".join(cts[c]) if u else None]+([r3(fl(c5[c]["ratio_significant"])),r3(fl(c5[c]["ratio_top20"])),r3(fl(c5[c]["mean_ratio"])),round(fl(BD[c]["dnet"]),1),round(fl(BP[c]["dnet"]),1)] if u else [None]*5))
ex=[("Not human",660),("Not all primary data",689),("Not whole cells",624),("Not tissue",34),("Not 10x chemistry",48),("Integrated from several studies",6),("Fetal",30),("No DOI",2),("Study already used",2),("Donors not 8-100",111),("Cell number outside the range",32),("File larger than 4 GB",2)]; assert 2308-sum(v for _,v in ex)==68
S["S5"]=("Supplementary Table 5 | Selection and results of the 20 independent data sets.",["Selected from the CELLxGENE index by rules applied before any expression value was read. Order was shuffled once with a fixed seed; the first 20 were scored, each once.","Independence was checked by study DOI. Overlap of donors with earlier studies was not checked directly.","Blank ratio for significant factors: too few significant factors to evaluate. Ratios below 1 favour Hotspot + Harmony over WGCNA."],
 [("A. Exclusions, applied in this order",["Step","Data sets removed","Data sets left"],[["Public index",None,2308]]+[[k,v,2308-sum(z for _,z in ex[:i+1])] for i,(k,v) in enumerate(ex)]+[["One per study, at most two per tissue",24,44]]),
  ("B. Data sets in the order drawn",["Order","Status","Study","DOI","CELLxGENE data set","Tissue (first listed)","Condition (first 50 characters of the index entry)","Donors","Cells","Cell types scored","Ratio, significant factors","Ratio, top 20","Mean ratio","Change in net recovery, ChIP-seq","Change in net recovery, perturbation"],q5)])
# ---- Table 6
S["S9"]=("Supplementary Table 9 | Computing environments.",["Versions were read from the installed environments after the analysis.","Random seed 20261216 unless a script states otherwise."],
 [("A. Software",["Environment","Used for","Software","Version"],[[a,b,s,v] for a,b,L_ in[
  ("R, single-cell environment","Figs 1c,d and 2-6 (networks, scoring, statistics)",[("R","4.3.3"),("WGCNA","1.73"),("hdWGCNA","0.4.13"),("Seurat","5.3.0"),("dynamicTreeCut","1.63.1"),("fastcluster","1.3.0"),("igraph","2.1.4"),("leidenbase","0.1.32"),("ica","1.0.3"),("Matrix","1.7.5"),("data.table","1.18.2.1")]),
  ("R, system module","Re-analysis of four published studies (Fig. S3)",[("R","4.4.0"),("WGCNA","1.74")]),
  ("Python, Hotspot","Hotspot, Hotspot + Harmony, Hotspot + Leiden",[("Python","3.12.4"),("hotspotsc","1.1.3"),("harmonypy","0.0.10"),("leidenalg","0.12.0"),("igraph","1.0.0"),("scikit-learn","1.10.0"),("numpy","2.2.6"),("scipy","1.18.1"),("anndata","0.13.5")]),
  ("Python, cNMF","cNMF",[("Python","3.12.4"),("cnmf","1.7.1"),("scanpy","1.12.6"),("scikit-learn","1.10.0"),("numpy","2.5.5"),("scipy","1.18.1")]),
  ("Python, figures","Figures and the planning script",[("Python","3.12.4"),("matplotlib","3.11.2"),("numpy","2.2.6"),("scipy","1.18.1")]),
  ("Python, tables","Supplementary tables",[("Python",sys.version.split()[0]),("openpyxl",__import__("openpyxl").__version__)])] for s,v in L_]),
  ("B. Benchmarks",["Benchmark","File","Gene sets","Use"],[["ChIP-seq (main)","ENCODE and ChEA Consensus TFs from ChIP-X",104,"94 transcription factors (10 have two sets). Sets with 10-1,000 genes among the 2,000 analysed"],["Perturbation (secondary)","TF Perturbations Followed by Expression",952,"Human experiments only; up- and down-regulated genes are separate sets"]])])
# ---- Table 1, part D: blinded human re-reading (判定基準_監査の人間ブラインド読み直し)
_TY={int(r["idx"]):r for r in TY}; _K={r["blind_id"]:int(r["idx"]) for r in rd("release/blind_key_DO_NOT_OPEN.csv")}; _H={r["blind_id"]:r["answer"] for r in rd("results/pmc_trend/blind/answers.csv")}
_M={"strict":"A","broad_only":"B","none":"C","general_only":"C"}; _R=[(_TY[i]["period"],_H[b],_M[_TY[i]["label"]]) for b,i in _K.items()]; assert len(_R)==60
_d=[]
for per_ in ["2015-18","2019-21","2022-25",None]:
    x=[r for r in _R if per_ is None or r[0]==per_]
    _d.append([per_.replace("-","-20") if per_ else "All",len(x),sum((h=="A")==(a=="A") for _,h,a in x),*[sum(h==c for _,h,_a in x) for c in "ABC"],*[sum(a==c for _,_h,a in x) for c in "ABC"]])
S["S1"][2].append(("D. Blinded human re-reading of 60 excerpts (kappa 0.965 for type stated or not; 0.969 for three categories)",["Period","Excerpts","Agreement, type stated or not","Human A","Human B","Human C","AI A","AI B","AI C"],_d))
# ---- Table 7 (illustration from saved components; scripts/192_budget_illustration.R)
BU=rd("results/truth/budget_illustration.csv"); assert len(BU)==9
q7=lambda part: [[int(fl(r["donors"])),int(fl(r["cells_per_donor"])),int(fl(r["total_cells"])),int(fl(r["cost"])),r3(fl(r["variance_ratio"])),f'{fl(r["ratio_min"]):.2f}-{fl(r["ratio_max"]):.2f}',r3(fl(r["reproducibility"])),f'{fl(r["repro_min"]):.2f}-{fl(r["repro_max"]):.2f}',round(100*fl(r["donor_share"]))] for r in BU if r["comparison"].startswith(part)]
H7=["Donors","Cells per donor","Total cells","Cost (cell units)","Variance ratio to 20 x 5,000","Range over data sets","Reproducibility of correlations","Range over data sets ","Donor share of variance (%)"]
S["S6"]=("Supplementary Table 6 | Illustration: the same budget spent on different designs.",["An illustration, not a new analysis: the formulas of Fig. 6 applied to the saved components of 49 cell types in 11 data sets (tools/coexpr_design.R, scripts/192_budget_illustration.R). Values are medians over cell types within data sets, then over data sets, as in Fig. 6; ranges are over the 11 data-set medians.","Variance is that of a within-donor gene-gene correlation averaged over donors; reproducibility is tau2/(tau2 + V). Neither concerns modules or recovered targets directly. Cell numbers above 100 per donor are extrapolations from the components.","Cost assumes that one donor costs as much as 1,000 cells (the middle cost ratio of Fig. 6d). Real costs differ; enter your own in the tool."],
 [("A. Same number of cells (100,000)",H7,q7("A")),("B. Same cost (120,000 cell units)",H7,q7("B"))])
# ---- Table 9 (post hoc: Fig. 2 mechanism in unsigned networks)
import statistics
def abl(f,change):
    g={}
    for r in rd(f):
        if r["change"]!=change: continue
        for m in ("ARI","coph","rankTOM"):
            v=fl(r[m])
            if v==v: g.setdefault((r["src"],r["tom"],r["link"],r["cut"],m,r["ds"]),[]).append(v)
    out={}
    for (src,t,l,c,m,ds),v in g.items(): out.setdefault((src,t,l,c,m),[]).append(sum(v)/len(v))
    return {k:(statistics.median(v),len(v)) for k,v in out.items()}
SG=abl("results/truth/ablation.csv","beta"); UG=abl("results/truth/ablation_unsigned.csv","beta")
R9=[("Rank correlation of TOM values",("TOM","average","dyn","rankTOM")),("Rank correlation of tree heights (TOM, average linkage)",("TOM","average","dyn","coph")),("Module agreement, fixed height (WGCNA procedure)",("TOM","average","dyn","ARI")),("Module agreement, same tree cut into 30 groups",("TOM","average","k30","ARI")),("Module agreement, no TOM, complete linkage, fixed height",("none","complete","dyn","ARI")),("Module agreement, complete linkage with TOM, fixed height",("TOM","complete","dyn","ARI")),("Module agreement, Leiden, beta in edge weights",("L_beta","leiden","leiden","ARI")),("Module agreement, Leiden, graph built from TOM",("L_tom","leiden","leiden","ARI"))]
c9=lambda D,src,k: f"{r3(D[(src,)+k][0])} ({D[(src,)+k][1]})"
assert abs(SG[("bulk","TOM","average","dyn","ARI")][0]-0.5789)<1e-3 and abs(UG[("bulk","TOM","average","dyn","ARI")][0]-0.574)<1e-3
S["S3"]=("Supplementary Table 3 | The mechanism of Fig. 2 in unsigned networks (post hoc).",["Post hoc check, prespecified in its own record (Supplementary Table 2, A16): the comparison of Fig. 2 repeated with unsigned networks and unsigned TOM, beta 5, 6 and 7 in both bulk and single-cell data (scripts/194_ablation_unsigned.R). Signed values are those of Fig. 2 (bulk beta 10, 12, 14; single-cell 7, 9, 11).","Medians over data sets (cell types averaged within single-cell data sets) of the mean over the three pairs of powers; in parentheses, the number of data sets. Modules were not merged."],
 [("A. Changing beta within a network type",["Measure","Signed, bulk","Signed, single-cell","Unsigned, bulk","Unsigned, single-cell"],[[n,c9(SG,"bulk",k),c9(SG,"sc",k),c9(UG,"bulk",k),c9(UG,"sc",k)] for n,k in R9])])
# ---- Table 8 (no method in this table was run)
S["S7"]=("Supplementary Table 7 | Methods not compared, and what a fair test of each would need.",["No method in this table was run. Each produces, or can be made to produce, gene sets that tools/coexpr_score.R can score with the protocol used here: donor halves, randomized targets, prespecified threshold, then one test in unused data.","A method missing from this paper has not been shown to fail or to succeed."],
 [("A. Method families",["Family","Examples","Output","Scored by the same protocol?","Why not compared here","What a fair test needs"],[
  ["Regulon inference with motif pruning","SCENIC (ref. 17)","Regulons: a transcription factor and its predicted targets","Yes, regulons as gene sets","Regulons are named after their factor and pruned with motif data, so recovery of that factor's targets is partly built in","A benchmark independent of the data used for pruning; the same donor splits and threshold"],
  ["Tree-based regulatory network inference","GENIE3 (Huynh-Thu et al., PLoS One 2010, doi:10.1371/journal.pone.0012776); GRNBoost2 (Moerman et al., Bioinformatics 2019, doi:10.1093/bioinformatics/bty916)","Ranked factor-target edges","Yes, after a rule turns edges into gene sets","The output is edges, not modules; the rule that makes gene sets is a new setting that would have to be fixed first","A thresholding rule written before scoring, then the same splits and threshold"],
  ["Foundation-model gene embeddings","scGPT (ref. 18); Geneformer (ref. 19)","Gene embeddings; modules after clustering","Yes, after clustering","Pretraining corpora may include the public data used here, so independence could not be checked as it was for the 20 data sets","Data sets absent from pretraining; a clustering rule fixed in advance"],
  ["Co-expression estimators for single-cell counts","CS-CORE (Su et al., Nat. Commun. 2023, doi:10.1038/s41467-023-40503-7)","Cell-type-specific co-expression matrix","Yes, with the same tree cutting or Leiden","Not among the prespecified alternatives. It models measurement error, which relates to the cell term of Fig. 6, not to differences between donors","Prespecification as for the 19 alternatives, then one test in unused data"],
  ["Other metacell constructions","SEACells (Persad et al., Nat. Biotechnol. 2023, doi:10.1038/s41587-023-01716-9)","Metacells, used as input to any network method","Yes","Changes the input rather than the network; metacells built within donors, with Leiden clustering, were tested (ratio 0.98)","The same as above, with metacell settings fixed in advance"],
  ["Multiscale filtered networks","MEGENA (Song & Zhang, PLoS Comput. Biol. 2015, doi:10.1371/journal.pcbi.1004574)","Modules at several scales","Yes, at a chosen scale","The choice of scale is an additional setting; developed for bulk data","A rule for the scale fixed in advance"]])])
# ---- write
wb=Workbook(); wb.remove(wb.active); F="Arial"; head=PatternFill("solid",fgColor="E9EEF3"); thin=Side(style="thin",color="999999")
for nm,(title,notes,parts) in sorted(S.items()):
    ws=wb.create_sheet("Table "+nm); ws.sheet_view.showGridLines=False; w=C.defaultdict(lambda:8); ws["A1"]=title; ws["A1"].font=Font(name=F,size=12,bold=True); r=2
    for t in notes: ws.cell(r,1,t).font=Font(name=F,size=9,color="444444"); r+=1
    for pi,(pt,hd,rows_) in enumerate(parts):
        r+=1; ws.cell(r,1,pt).font=Font(name=F,size=10,bold=True); r+=1
        for j,h in enumerate(hd,1):
            c=ws.cell(r,j,h.strip()); c.font=Font(name=F,size=9,bold=True); c.fill=head; c.alignment=Alignment(wrap_text=True,vertical="top"); c.border=Border(bottom=thin)
        for row in rows_:
            r+=1; assert len(row)==len(hd),(nm,pt,row)
            for j,v in enumerate(row,1):
                c=ws.cell(r,j,v); c.font=Font(name=F,size=9); s_=isinstance(v,str); c.alignment=Alignment(wrap_text=s_,vertical="top",horizontal="left" if s_ else None)
                if isinstance(v,float): c.number_format="0.000" if "atio" in hd[j-1] or ("95%" in hd[j-1] and nm!="S1") else "0.0"
                elif isinstance(v,int) and not hd[j-1].startswith(("Year","No.","Order")): c.number_format="#,##0"
                w[j]=max(w[j],min(52,(len(v)*.55 if len(v)>60 else len(v))+2) if s_ else 10)
        r+=1
        with open(f"{SUP}/tables/Table_{nm}{pt[0]}.csv","w",newline="",encoding="utf-8-sig") as f: csv.writer(f).writerows([[h.strip() for h in hd]]+rows_)
    for j,x_ in w.items(): ws.column_dimensions[ws.cell(1,j).column_letter].width=x_
    for row in ws.iter_rows(min_row=2+len(notes)):             # explicit heights: some viewers do not fit wrapped rows
        h=max([math.ceil(len(str(c.value))*1.12/w[c.column]) for c in row if c.value is not None and c.alignment.wrap_text] or [1]); ws.row_dimensions[row[0].row].height=12.5*h+2
    ws.page_setup.orientation="landscape"; ws.page_setup.fitToWidth=1; ws.page_setup.fitToHeight=0; ws.sheet_properties.pageSetUpPr.fitToPage=True
wb.save(f"{SUP}/tables/Supplementary_Tables.xlsx")
for nm in S: print(nm,[(p_[0],len(p_[2])) for p_ in S[nm][2]])
print("wrong predictions in A:",[(m[0],m[2]) for m in miss]); [print(r[:3],r[6:16]) for r in rows]; [print(a) for a in ax]; [print(a) for a in p1]
