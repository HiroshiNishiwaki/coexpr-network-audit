# Pathway flips when each network type uses its own appropriate power. Rules: 判定基準_相関推定量_計算前.md 追記2
s136 <- readLines("./scripts/136_multiverse51.R"); eval(parse(text=s136[1:(grep("^## ---- one cohort",s136)-1)]))
s138 <- readLines("scripts/138_pathway_targets.R"); a <- grep("^RD <- ",s138); b <- grep("^## -.*idea 1",s138); eval(parse(text=s138[a[1]:(b[1]-1)]))
E5 <- fread("results/estimators/real51.csv")[est=="pearson"]
one <- function(cn){ z <- getco(cn); X <- z$X; N <- nrow(X); p <- ncol(X); gn <- colnames(X); if(z$src=="TCGA") assign("CT",cn,envir=e13)
  ev <- eigen(crossprod(zs5(X))/N,symmetric=TRUE); ev$values <- pmax(ev$values,0); C <- clean5(ev,"raw",(1+sqrt(p/N))^2,p,N)$C
  q <- E5[cohort==cn]; HS <- lapply(COL,function(cl){ h <- lapply(cl,function(s) intersect(s,gn)); h[sapply(h,length)>=5] })
  un <- function(P,ty,mc){ l <- mmerge(cutx(C,P,ty),X,mc); dt <- dtest(z,l,X); if(is.null(dt)) return(character(0)); s <- dt$k[which(p.adjust(dt$p,"BH")<.05)]; gn[l %in% s] }
  S <- list(faq=c(12L,6L),own=c(if(q$p0_na) 12L else q$p0,q$pu))
  rbindlist(lapply(names(S),function(m) rbindlist(lapply(c(.25,.45),function(mc){ ga <- un(S[[m]][1],"signed",mc); gb <- un(S[[m]][2],"unsigned",mc)
    rbindlist(lapply(names(HS),function(cn2){ x <- top3(ga,gn,HS[[cn2]]); y <- top3(gb,gn,HS[[cn2]]); data.table(cohort=cn,mode=m,mch=mc,coll=cn2,nx=length(x),ny=length(y),
      changed=as.integer(!(length(x)&&length(y)&&x[1]==y[1])),j3=jac(x,y)) })) })))) }
R <- rbindlist(mclapply(CO,function(cc) tryCatch(one(cc),error=function(e) data.table(cohort=cc,err=conditionMessage(e))),mc.cores=8,mc.preschedule=FALSE),fill=TRUE)
if(!"err"%in%names(R)) R[,err:=NA_character_]; print(R[!is.na(err),.(cohort,err)]); R <- R[is.na(err)]; fwrite(R,"results/pathway/fair_pairs.csv")
cat("\n===== FAIR POWER, BULK =====\n")
U <- R[nx>0|ny>0]; B <- U[nx>0&ny>0]; m <- B[,.(x=mean(changed)),by=.(mode,coll,cohort)][,.(cohorts_both=.N,median_replaced=median(x)),by=.(mode,coll)]
A <- merge(U[,.(usable=.N,changed=sum(changed),vanished=sum(nx==0|ny==0)),by=.(mode,coll)],B[,.(both=.N,replaced=sum(changed),j3=round(median(j3),3)),by=.(mode,coll)],by=c("mode","coll"),all=TRUE)
print(merge(A,m,by=c("mode","coll"),all=TRUE)); cat("pairs total per mode x coll:",R[,.N,by=.(mode,coll)]$N[1],"\ndone\n")
