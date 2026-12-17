# Round-1 summary: ratio to "single" per unit -> dataset mean -> median over datasets. Rules: 判定基準_単一細胞処方箋_開発_計算前.md
library(data.table); options(width=200)
R <- rbindlist(lapply(list.files("results/truth/sc_dev1","csv$",full.names=TRUE),fread),fill=TRUE); fwrite(R,"results/truth/sc_dev1_all.csv")
cat("datasets",uniqueN(R$ds),"units",uniqueN(R[,paste(ds,ct)]),"| patient split usable:",uniqueN(R[!is.na(D20),paste(ds,ct)]),"units",uniqueN(R[!is.na(D20),ds]),"datasets\n")
B <- R[me=="single"]; K <- c("ds","ct","truth"); Z <- merge(R,B,by=K,suffixes=c("",".0")); md <- function(x) if(all(is.na(x))) NA_real_ else median(x,na.rm=TRUE)
rt <- function(a,b) fifelse(b>0,a/b,NA_real_)
Z[,`:=`(rA=rt(A,A.0),rA20=rt(A20,A20.0),rC=rt(C,C.0),rC20=rt(C20,C20.0),rD=rt(D,D.0),rD20=rt(D20,D20.0),dnet=net-net.0,dnetx=netx-netx.0)]
v <- c("rA","rA20","rC","rC20","rD","rD20","dnet","dnetx"); P <- Z[,lapply(.SD,function(x) if(all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE)),by=.(me,truth,ds),.SDcols=v]
cat("\n== median over datasets, vs single ==\n"); S <- P[,c(lapply(.SD,md),list(nD=sum(!is.na(rD)),nD20=sum(!is.na(rD20)))),by=.(truth,me),.SDcols=v]; S[,line:=rowMeans(cbind(rD,rD20),na.rm=TRUE)]; print(S[order(truth,line)],digits=2)
w <- c("A","A20","C","C20","D","D20","D20n","Ccom","Dcom","DJ","net","hits","nmod"); Q <- R[,lapply(.SD,function(x) if(all(is.na(x))) NA_real_ else mean(as.numeric(x),na.rm=TRUE)),by=.(me,truth,ds),.SDcols=w]
cat("\n== raw medians over datasets ==\n"); print(Q[,lapply(.SD,md),by=.(truth,me),.SDcols=w][order(truth,me)],digits=2)
G <- merge(S[truth=="chip",.(me,line,dnet)],S[truth=="perturb",.(me,dnetP=dnet)],by="me"); cat("\n== selection line (chip D ratio <= .85, net >= 0 both) ==\n"); print(G[,pass:=line<=.85&dnet>=0&dnetP>=0][order(line)],digits=3)
