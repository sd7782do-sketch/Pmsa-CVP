###############################################################################
# Pmsa v8 - il contributo della CO dipende dalla funzione di pompa? (esplorativo)
#
# Ipotesi: dove la funzione cardiaca e' compromessa, le variazioni di CO sono
# maggiori rispetto a quelle di CVP, quindi il termine CO pesa di piu'.
#
# Non serve MIMIC-IV-ECHO: tre proxy gia' disponibili nei dati estratti.
#   A. gittata basale (terzili)
#   B. resistenze basali (terzili)      -> alte SVR + bassa CO = pompa scarsa
#   C. inotropo in corso al basale      -> dobutamina o milrinone
#
# ESPLORATIVO. Con 287 episodi i terzili fanno ~95 episodi: gli intervalli
# saranno larghi e verosimilmente sovrapposti. Il punto non e' dimostrare una
# differenza, e' vedere se il segno va nella direzione attesa.
###############################################################################

library(duckdb); library(data.table)
set.seed(20261216)

MIMIC <- "C:/Users/sd778/Desktop/mimiciv"
OUT   <- file.path(MIMIC, "pmsa_jcmc")
B     <- 2000

d <- fread(file.path(OUT, "D1_mimic.csv"))

contrib <- function(x) {
  X <- 0.96*x$d_cvp; Y <- 0.04*x$d_map; Z <- x$cc*x$d_co
  D <- X + Y + Z; vd <- var(D)
  list(S_cvp = cov(X,D)/vd, S_map = cov(Y,D)/vd, S_co = cov(Z,D)/vd)
}
boot_Sco <- function(x, B = 2000) {
  ids <- unique(x$stay_id)
  rep <- replicate(B, {
    sel <- sample(ids, length(ids), replace = TRUE)
    z <- rbindlist(lapply(sel, function(i) x[stay_id == i]))
    if (nrow(z) < 10) return(NA_real_)
    contrib(z)$S_co
  })
  quantile(rep, c(.025,.975), na.rm = TRUE)
}
riga <- function(x, strato, etichetta) {
  if (nrow(x) < 20) return(NULL)
  k <- contrib(x); ci <- boot_Sco(x, B)
  data.table(criterio = strato, gruppo = etichetta,
             episodi = nrow(x), pazienti = uniqueN(x$stay_id),
             co_bas = round(median(x$co_0, na.rm=TRUE), 2),
             sd_dcvp = round(sd(0.96*x$d_cvp), 2), sd_dco = round(sd(x$cc*x$d_co), 2),
             S_cvp = round(k$S_cvp, 3), S_co = round(k$S_co, 3),
             S_co_lo = round(ci[1], 3), S_co_hi = round(ci[2], 3),
             rho = round(cor(x$d_pmsa, x$d_cvp, method="spearman"), 3))
}

## --------------------------------------------- A. gittata basale -----------
d[, terz_co := cut(co_0, breaks = quantile(co_0, c(0,1/3,2/3,1), na.rm=TRUE),
                   include.lowest = TRUE, labels = c("low","mid","high"))]
## --------------------------------------------- B. resistenze basali --------
d[, svr_0 := (map_0 - cvp_0)/co_0*80]
d[, terz_svr := cut(svr_0, breaks = quantile(svr_0, c(0,1/3,2/3,1), na.rm=TRUE),
                    include.lowest = TRUE, labels = c("low","mid","high"))]

## --------------------------------------------- C. inotropo al basale -------
# dobutamina 221653, milrinone 221986: in corso nell'ora precedente lo switch
con <- dbConnect(duckdb(), dbdir = file.path(OUT, "pmsa.duckdb"))
p_in <- list.files(MIMIC, "^inputevents\\.csv\\.gz$", recursive = TRUE, full.names = TRUE)
p_in <- normalizePath(p_in[!grepl("/(eICU|nwc|MC_MED)/", p_in)][1], winslash = "/")
ino <- as.data.table(dbGetQuery(con, sprintf("
  SELECT DISTINCT c.ep_id
  FROM coorte c
  JOIN read_csv_auto('%s') i ON i.stay_id = c.stay_id
  WHERE i.itemid IN (221653, 221986) AND i.rate IS NOT NULL AND i.rate > 0
    AND i.starttime::TIMESTAMP <= c.t_switch
    AND i.endtime::TIMESTAMP   >= c.t_switch - INTERVAL '60 minutes'", p_in)))
dbDisconnect(con, shutdown = TRUE)
d[, inotropo := ep_id %in% ino$ep_id]
cat(sprintf("\nEpisodi con dobutamina o milrinone in corso: %d su %d (%.1f%%)\n",
            sum(d$inotropo), nrow(d), 100*mean(d$inotropo)))

## --------------------------------------------- risultati -------------------
cat("\n=== Contributo del termine CO per strato (esplorativo) ===\n")
res <- rbindlist(list(
  riga(d, "tutti", "intera coorte"),
  rbindlist(lapply(levels(d$terz_co),  function(g) riga(d[terz_co  == g], "gittata basale", g))),
  rbindlist(lapply(levels(d$terz_svr), function(g) riga(d[terz_svr == g], "SVR basali", g))),
  riga(d[inotropo == TRUE],  "inotropo", "in corso"),
  riga(d[inotropo == FALSE], "inotropo", "assente")), fill = TRUE)
print(res)
fwrite(res, file.path(OUT, "T10_fenotipi.csv"))

cat("\n--- COME LEGGERLO ---\n")
cat("Attesa dell'ipotesi: S_co piu' alto dove la gittata basale e' bassa,\n")
cat("dove le SVR sono alte, e dove e' in corso un inotropo.\n")
cat("Se il segno va in quella direzione in tutti e tre i criteri, e' un indizio\n")
cat("coerente da riportare come esplorativo, anche con intervalli sovrapposti.\n")
cat("Se i tre criteri si contraddicono, non c'e' segnale: dirlo e fermarsi.\n")
cat("Guarda anche sd_dcvp e sd_dco: il meccanismo dell'ipotesi e' che cambi\n")
cat("il loro rapporto, non direttamente S_co.\n")
