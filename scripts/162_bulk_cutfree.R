# Exploratory. Rules: 探索_バルク切らない経路解析_計算前.md
src <- readLines("./scripts/136_multiverse51.R"); eval(parse(text=src[seq_len(grep("^## ---- one cohort",src)-1L)]))
FAM <- list(HNSC=c("GSE117973","GSE41613","GSE65858","HNSC"),BRCA=c("GSE20685","GSE21653","BRCA"),LUNG=c("GSE30219","GSE68465","LUAD","LUSC"),CRC=c("GSE39582","GSE87211","COAD","READ"))
rg <- function(f){ g <- strsplit(readLines(f),"\t"); names(g) <- sapply(g,`[`,1); lapply(g,function(x) x[-(1:2)]) }
COL <- list(GOBP=rg("data/msigdb_c2c5/c5.go.bp.v2024.1.Hs.symbols.gmt"),KEGG=rg("data/msigdb_c2c5/c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt")); CO <- unlist(FAM,use.names=FALSE); fam <- rep(names(FAM),lengths(FAM))
H <- mclapply(CO,function(cn) tryCatch({ z <- readRDS(sprintf("results/multiverse51/rds/%s.rds",cn)); X <- getco(cn)$X; stopifnot(identical(colnames(X),z$gn)); gn <- z$gn; p <- length(gn); G <- as.data.table(z$G); set.seed(20261216)
 l <- z$L[,which(G$type=="signed"&G$mch==.45&G$dp==0)]; t <- table(l[l!=0]); base <- which(l==as.integer(names(t)[which.max(t)])); ng <- length(base)
 f <- svd(scale(X[,base,drop=FALSE]),nu=1,nv=0)$u[,1]; f <- f*sign(mean(cor(X[,base,drop=FALSE],f))); r <- rank(as.numeric(cor(X,f)))
 list(ng=ng,pv=lapply(COL,function(cl){ h <- lapply(cl,intersect,gn); h <- h[lengths(h)>=5&lengths(h)<=500]; ii <- lapply(h,match,gn); n <- lengths(ii); q <- sapply(ii,function(i) sum(i%in%base)); W <- sapply(ii,function(i) sum(r[i]))-n*(n+1)/2
  data.table(set=names(h),ora=phyper(q-1,n,p-n,ng,lower.tail=FALSE),con=pnorm((W-n*(p-n)/2-.5)/sqrt(n*(p-n)*(p+1)/12),lower.tail=FALSE),tie=runif(length(h))) })) },error=function(e) conditionMessage(e)),mc.cores=8)
ok <- sapply(H,is.list); if(any(!ok)) print(H[!ok]); stopifnot(all(ok)); print(data.table(CO,fam,largest=sapply(H,`[[`,"ng")))
top <- function(d,s,m,n){ d <- d[set%in%s]; setorderv(d,c(m,"tie")); head(d$set,n) }; O <- list()
for(i in seq_along(CO)) for(j in seq_along(CO)) if(i!=j) for(cn in names(COL)){ a <- H[[i]]$pv[[cn]]; b <- H[[j]]$pv[[cn]]; s <- intersect(a$set,b$set); for(K in c(5,10,20,50)) O[[length(O)+1]] <- data.table(a=CO[i],b=CO[j],fam=fam[i],same=fam[i]==fam[j],coll=cn,K=K,ora=length(intersect(top(a,s,"ora",K),top(b,s,"ora",K))),con=length(intersect(top(a,s,"con",K),top(b,s,"con",K)))) }
O <- rbindlist(O); dir.create("results/cutfree",showWarnings=FALSE); fwrite(O,"results/cutfree/bulk_pairs.csv")
W <- dcast(O[,.(ora=mean(ora),con=mean(con)),by=.(a,fam,same,coll,K)],a+fam+coll+K~same,value.var=c("ora","con")); W[,`:=`(d_ora=ora_TRUE-ora_FALSE,d_con=con_TRUE-con_FALSE)]; fwrite(W,"results/cutfree/bulk_units.csv")
pw <- function(x,y) wilcox.test(x,y,paired=TRUE,exact=FALSE)$p.value
S <- W[,.(n=.N,ora_same=mean(ora_TRUE),ora_diff=mean(ora_FALSE),con_same=mean(con_TRUE),con_diff=mean(con_FALSE),d_ora=mean(d_ora),d_con=mean(d_con),win=sum(d_con>d_ora),loss=sum(d_con<d_ora),p=pw(d_con,d_ora),p_same=pw(con_TRUE,ora_TRUE)),by=.(coll,K)]; print(S,digits=3); cat("Holm K=20:",S[K==20,coll],p.adjust(S[K==20,p],"holm"),"\n")
print(W[K==20,.(d_ora=mean(d_ora),d_con=mean(d_con),ora_same=mean(ora_TRUE),con_same=mean(con_TRUE)),by=.(coll,fam)],digits=3)
