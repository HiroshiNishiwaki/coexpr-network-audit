# Registered tests for the extended single-cell validation (reads saved output only).
setwd("."); library(data.table); P <- fread("results/sc_ext/predictions.csv"); R <- fread("results/sc_ext/sc_ext.csv"); Z <- readRDS("results/sc_ext/stage2.rds"); UN <- P
sp <- function(x,y){ z <- suppressWarnings(cor.test(x,y,method="spearman",exact=FALSE)); c(rho=unname(z$estimate),p=z$p.value) }
med <- function(x) if(all(is.na(x))) NA_real_ else median(x,na.rm=TRUE)
A <- R[,.(J=med(J),J_split=med(J_split),J_rand=med(J_rand),w=w[1],ps=ps[1],pu=pu[1]),by=.(ds,ct,k,mode)]; A <- merge(A,P,by=c("ds","ct","k"))
cat("\nunits without J:",A[mode=="faq"&is.na(J),.N],"\n"); D <- A[k==25&mode=="faq"&is.finite(J)]; print(D[,.(ds,ct,lin,N,lam1_frac,w,Jhat2,J,J_split,J_rand)],digits=3,nrows=60)
cat("\n===== PRIMARY =====\n"); print(sp(D$Jhat2,D$J)); r0 <- sp(D$Jhat2,D$J)[1]; set.seed(20261216); B <- 10000; ix <- split(seq_len(nrow(D)),D$ds); x <- rank(D$Jhat2); y <- rank(D$J)
pr <- replicate(B,{ o <- seq_along(y); for(i in ix) if(length(i)>1) o[i] <- i[sample.int(length(i))]; cor(x,y[o]) }); cat("n",nrow(D),"datasets",length(ix),"null mean",mean(pr),"perm p(two-sided)",min(1,2*min((1+sum(pr>=r0-1e-12))/(B+1),(1+sum(pr<=r0+1e-12))/(B+1))),"\n")
cat("\n===== CONF 2 merge =====\n"); M <- D[,.(J=mean(J),S=mean(J_split),Rn=mean(J_rand)),by=ds]; print(M,digits=3); p2 <- max(wilcox.test(M$S,M$J,paired=TRUE,exact=FALSE)$p.value,wilcox.test(M$S,M$Rn,paired=TRUE,exact=FALSE)$p.value); cat("p(J)",wilcox.test(M$S,M$J,paired=TRUE,exact=FALSE)$p.value,"p(rand)",wilcox.test(M$S,M$Rn,paired=TRUE,exact=FALSE)$p.value,"units up",sum(D$J_split>D$J),"of",nrow(D),"share of disagreement",median((D$J_split-D$J)/(1-D$J)),"\n")
cat("\n===== CONF 3 partial(w,J|lam1) =====\n"); n <- nrow(D); a <- resid(lm(rank(D$w)~rank(D$lam1_frac))); b <- resid(lm(rank(D$J)~rank(D$lam1_frac))); r <- cor(a,b); t <- r*sqrt((n-3)/(1-r^2)); p3 <- 2*pt(-abs(t),n-3); cat("partial",r,"p",p3,"\nHolm(2,3):",p.adjust(c(p2,p3),"holm"),"\nlam1-J",sp(D$lam1_frac,D$J),"w-J",sp(D$w,D$J),"\n")
## confirmations 4 and 5
H <- lapply(Z,function(z) if(is.list(z)) z$aux); i25 <- which(!sapply(H,is.null)&!is.na(UN$lin)); ov4 <- list(); ov5 <- list(); ov <- function(a,b) length(intersect(a,b))
top <- function(d,s,m,n=20){ d <- d[set%in%s]; setorderv(d,c(m,"tie")); head(d$set,n) }
for(i in i25) for(j in i25) if(UN$ds[i]!=UN$ds[j]){ a <- H[[i]]; b <- H[[j]]; same <- UN$lin[i]==UN$lin[j]
 if(same){ g <- intersect(a$gn,b$gn); f <- function(z,n) head(z[z%in%g],n); ref <- f(b$single,50); ov4[[length(ov4)+1]] <- data.table(i=i,j=j,lin=UN$lin[i],single=ov(f(a$single,20),ref),cont=ov(f(a$cont,20),ref)) }
 for(cn in names(a$pv)){ s <- intersect(a$pv[[cn]]$set,b$pv[[cn]]$set); ov5[[length(ov5)+1]] <- data.table(i=i,j=j,same=same,coll=cn,ora=ov(top(a$pv[[cn]],s,"ora"),top(b$pv[[cn]],s,"ora")),con=ov(top(a$pv[[cn]],s,"con"),top(b$pv[[cn]],s,"con"))) } }
O4 <- rbindlist(ov4); O5 <- rbindlist(ov5); fwrite(O4,"results/sc_ext/conf4.csv"); fwrite(O5,"results/sc_ext/conf5.csv")
U4 <- O4[,.(single=mean(single),cont=mean(cont)),by=.(i,lin)]; p4 <- wilcox.test(U4$cont,U4$single,paired=TRUE,exact=FALSE)$p.value; cat("\n===== CONF 4 hubs =====\n"); cat("units",nrow(U4),"single",mean(U4$single),"cont",mean(U4$cont),"p",p4,"win/tie/loss",sum(U4$cont>U4$single),sum(U4$cont==U4$single),sum(U4$cont<U4$single),"\n"); print(U4[,.(n=.N,single=mean(single),cont=mean(cont)),by=lin],digits=3)
W <- dcast(O5[,.(ora=mean(ora),con=mean(con)),by=.(i,same,coll)],i+coll~same,value.var=c("ora","con")); W <- W[complete.cases(W)]; W[,`:=`(d_ora=ora_TRUE-ora_FALSE,d_con=con_TRUE-con_FALSE)]
cat("\n===== CONF 5 cut-free pathways =====\n"); w5 <- W[,.(n=.N,ora_same=mean(ora_TRUE),ora_diff=mean(ora_FALSE),con_same=mean(con_TRUE),con_diff=mean(con_FALSE),d_ora=mean(d_ora),d_con=mean(d_con),p=wilcox.test(d_con,d_ora,paired=TRUE,exact=FALSE)$p.value,win=sum(d_con>d_ora),loss=sum(d_con<d_ora)),by=coll]; print(w5,digits=3); cat("Holm(4, 5 GOBP):",p.adjust(c(p4,w5[coll=="GOBP",p]),"holm"),"\n")
cat("\n===== DESCRIPTIVE =====\n"); print(A[is.finite(J),{ z <- sp(Jhat2,J); .(n=.N,J=median(J),below.5=sum(J<.5),split=median(J_split),rho=z[1],p=z[2],ps=as.numeric(med(ps)),pu=as.numeric(med(pu))) },by=.(mode,k)][order(mode,k)],digits=3)
ch <- function(a,b){ u <- !(is.na(a)&is.na(b)); a <- a[u]; b <- b[u]; sprintf("%d/%d",sum(is.na(a)|is.na(b)|a!=b),length(a)) }
for(v in c("go_s","go_u","kg_s","kg_u")) R[get(v)=="",(v):=NA]; print(R[mode=="faq",.(GOBP=ch(go_s,go_u),KEGG=ch(kg_s,kg_u)),by=.(k,mch)][order(k,mch)])
old <- fread("results/u1/u1_sc.csv"); cat("reference only, old+new pooled J:\n"); print(c(old=median(old$faq),new=median(D$J))); cat("done\n")
