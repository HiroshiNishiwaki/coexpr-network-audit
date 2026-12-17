library(data.table); B0 <- "./scratch/sc_ext/"; n <- function(l) if(is.null(l)) NA else length(setdiff(unique(l),0)); O <- list()
for(f in list.files(B0,"^fin_.*rds$",full.names=TRUE)){ a <- readRDS(f)$a; u <- sub("^fin_(.*)\\.rds$","\\1",basename(f)); h <- paste0(B0,"hs/",u,"/hs.csv"); hs <- if(file.exists(h)) fread(h) else NULL
 for(i in 1:3){ p <- paste0("D",i,c("a","b")); for(m in names(a$full)) O[[length(O)+1]] <- data.table(u=u,i=i,me=m,x=n(a[[p[1]]][[m]][[1]]),y=n(a[[p[2]]][[m]][[1]])); if(all(p%in%names(hs))) O[[length(O)+1]] <- data.table(u=u,i=i,me="hs",x=n(hs[[p[1]]]),y=n(hs[[p[2]]])) } }
O <- rbindlist(O); print(O[,.(splits=.N,computed=sum(!is.na(x)&!is.na(y)),both_empty=sum(x==0&y==0,na.rm=TRUE),one_empty=sum((x==0)!=(y==0),na.rm=TRUE)),by=me])
