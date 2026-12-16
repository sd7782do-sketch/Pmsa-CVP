# Supplemental sensitivity check, separate from the original S1 script.
# Set MIMIC_DIR to the local MIMIC-IV root and run after the primary pipeline.
# Produces aggregate output only. Do not upload source data or local caches.
library(DBI)
library(duckdb)
local({
  root <- Sys.getenv("MIMIC_DIR")
  stopifnot(nzchar(root), dir.exists(root))
  out <- file.path(root, "pmsa_jcmc")
  d1 <- file.path(out, "D1_mimic.csv")
  inp <- list.files(root, "^inputevents[.]csv[.]gz$", recursive=TRUE, full.names=TRUE)
  stopifnot(length(inp)==1L, file.exists(d1))
  con <- dbConnect(duckdb(), dbdir=":memory:")
  q <- function(f) as.character(dbQuoteString(con, normalizePath(f,winslash="/")))
  x <- tryCatch(dbGetQuery(con, sprintf("
    WITH e AS (SELECT *, CAST(t_switch AS TIMESTAMP) AS ts FROM read_csv_auto(%s)),
    m AS (SELECT stay_id,itemid,starttime::TIMESTAMP AS t0,endtime::TIMESTAMP AS t1
          FROM read_csv_auto(%s) WHERE rate>0 AND itemid IN (221653,221986,221289,221662)),
    flags AS (
      SELECT e.ep_id, max(CASE WHEN itemid IN (221653,221986) THEN 1 ELSE 0 END) AS dm,
             max(CASE WHEN itemid IN (221289,221662) THEN 1 ELSE 0 END) AS ed
      FROM e LEFT JOIN m ON e.stay_id=m.stay_id AND m.t0<=e.ts
        AND m.t1>=e.ts-INTERVAL '60 minutes' GROUP BY e.ep_id)
    SELECT stay_id, d_pmsa, d_cvp, d_co, cc, dm, ed FROM e JOIN flags USING(ep_id)",q(d1),q(inp))),
    finally=dbDisconnect(con,shutdown=TRUE))
  print(with(x,table(dobutamine_milrinone=dm,epinephrine_dopamine=ed)))
  if(nrow(x)!=287 || sum(x$dm)!=129 || length(unique(x$stay_id))!=196)
    stop("Cohort or exposure differs from S1. Reconcile before interpreting.")
  # Contrast both groups jointly to preserve shared ICU stays.
  stats <- function(i,flag){
    f <- function(j){
      y <- x$d_pmsa[j]
      if(length(j)<2 || !isTRUE(var(y)>0)) return(rep(NA_real_,3))
      c(cov(0.96*x$d_cvp[j],y)/var(y),cov(x$cc[j]*x$d_co[j],y)/var(y),
        suppressWarnings(cor(x$d_cvp[j],y,method="spearman")))
    }
    a <- f(i[flag[i]]); b <- f(i[!flag[i]])
    setNames(c(a,b,a[2]-b[2]),c("CVP_yes","CO_yes","rho_yes","CVP_no","CO_no","rho_no","CO_yes_minus_no"))
  }
  set.seed(20261216)
  run <- function(label,keep,flag){
    i <- which(keep)
    clusters <- split(i,as.character(x$stay_id[i]))
    n <- length(clusters)
    stopifnot(n>1L)
    est <- stats(i,flag)
    sims <- replicate(2000,stats(unlist(clusters[sample.int(n,n,replace=TRUE)],use.names=FALSE),flag))
    ci <- t(apply(sims,1,quantile,c(.025,.975),na.rm=TRUE))
    data.frame(analysis=label,yes=sum(flag[i]),no=sum(!flag[i]),metric=names(est),
               estimate=unname(est),lower=ci[,1],upper=ci[,2],valid=rowSums(is.finite(sims)),row.names=NULL)
  }
  all_rows <- rep(TRUE,nrow(x))
  results <- rbind(run("original_DM",all_rows,x$dm==1),
                   run("DM_excluding_ED",x$ed==0,x$dm==1),
                   run("any_of_four",all_rows,x$dm==1 | x$ed==1))
  print(results,digits=4)
  write.csv(results,file.path(out,"S1_inotrope_sensitivity.csv"),row.names=FALSE)
})
