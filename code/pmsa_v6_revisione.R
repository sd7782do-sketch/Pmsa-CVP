###############################################################################
# Pmsa v6 - risposte ai tre punti analitici della revisione
#
# 1. DECOMPOSIZIONE DELLA VARIANZA CORRETTA.
#    Sbagliata: quota_i = Var(X_i) / sum(Var(X_i))  -> ignora le covarianze.
#    Corretta:  S_i = Cov(X_i, dPmsa) / Var(dPmsa)  -> somma esattamente a 1.
#    Lo script riporta entrambe, cosi' si vede quanto pesava l'errore.
#
# 2. DISCORDANZA fra dPmsa e dCVP: quanto spesso l'analogo dice qualcosa di
#    diverso dalla sola CVP. Residuo = dPmsa - 0.96*dCVP = 0.04*dMAP + c*dCO.
#
# 3. BOOTSTRAP per paziente/caso sulle quote e su rho, e confronto VitalDB
#    sulle sole finestre comuni alle due condizioni.
#
# Richiede: D1_mimic.csv e D2_vitaldb.csv prodotti da pmsa_pipeline_finale.R
###############################################################################

library(data.table)
set.seed(20261216)

MIMIC <- Sys.getenv("MIMIC_DIR")
stopifnot(nzchar(MIMIC), dir.exists(MIMIC))
MIMIC <- normalizePath(MIMIC, winslash = "/", mustWork = TRUE)
OUT   <- file.path(MIMIC, "pmsa_jcmc")
B     <- 2000   # repliche bootstrap

d   <- fread(file.path(OUT, "D1_mimic.csv"))
vdb <- fread(file.path(OUT, "D2_vitaldb.csv"))

## ====================== 1. DECOMPOSIZIONE CON LE COVARIANZE ================
# X = 0.96*dCVP, Y = 0.04*dMAP, Z = c*dCO
pmsa_decomp <- function(x, etichetta) {
  X <- 0.96*x$d_cvp; Y <- 0.04*x$d_map; Z <- x$cc*x$d_co
  D <- X + Y + Z                      # = d_pmsa, a meno di arrotondamenti
  vd <- var(D)
  data.table(
    coorte = etichetta, n = nrow(x),
    # corretta: somma a 1 per costruzione
    S_cvp = round(cov(X, D)/vd, 3), S_map = round(cov(Y, D)/vd, 3),
    S_co  = round(cov(Z, D)/vd, 3),
    # vecchia, mostrata solo per confronto
    vecchia_cvp = round(var(X)/(var(X)+var(Y)+var(Z)), 3),
    vecchia_co  = round(var(Z)/(var(X)+var(Y)+var(Z)), 3),
    # le covarianze, che prima sparivano
    cov_cvp_co = round(2*cov(X, Z)/vd, 3),
    cov_cvp_map = round(2*cov(X, Y)/vd, 3),
    cov_map_co  = round(2*cov(Y, Z)/vd, 3),
    # controllo di coerenza interna
    scarto_dpmsa = round(max(abs(D - x$d_pmsa), na.rm = TRUE), 6))
}

cat("\n=== 1. Decomposizione della varianza ===\n")
dec <- rbindlist(list(
  pmsa_decomp(d, "MIMIC-IV"),
  pmsa_decomp(vdb[fonte=="pulse_contour" & cond=="A_alta_risoluzione"], "VitalDB PC, full"),
  pmsa_decomp(vdb[fonte=="pulse_contour" & cond=="B_degradata"],        "VitalDB PC, degraded"),
  pmsa_decomp(vdb[fonte=="doppler" & cond=="A_alta_risoluzione"],       "VitalDB Doppler, full")))
print(dec)
stopifnot("Le quote corrette non sommano a 1" =
            all(abs(dec$S_cvp + dec$S_map + dec$S_co - 1) < 0.01))
fwrite(dec, file.path(OUT, "T6_decomposizione_corretta.csv"))
cat("S_* somma a 1 per costruzione. Se S_cvp differisce molto da vecchia_cvp,\n")
cat("le covarianze erano sostanziali e la vecchia tabella andava corretta.\n")

## ====================== 2. DISCORDANZA CLINICA =============================
cat("\n=== 2. Quanto l'analogo dice di diverso dalla sola CVP ===\n")
disc <- function(x, etichetta) {
  r <- x$d_pmsa - 0.96*x$d_cvp          # = 0.04*dMAP + c*dCO
  segni <- sign(x$d_pmsa) != sign(x$d_cvp) & x$d_cvp != 0 & x$d_pmsa != 0
  data.table(coorte = etichetta, n = length(r),
             resid_mediana = round(median(abs(r), na.rm=TRUE), 2),
             resid_q25 = round(quantile(abs(r), .25, na.rm=TRUE), 2),
             resid_q75 = round(quantile(abs(r), .75, na.rm=TRUE), 2),
             resid_max = round(max(abs(r), na.rm=TRUE), 2),
             perc_oltre_1mmHg = round(100*mean(abs(r) > 1, na.rm=TRUE), 1),
             perc_oltre_2mmHg = round(100*mean(abs(r) > 2, na.rm=TRUE), 1),
             perc_segno_discorde = round(100*mean(segni[is.finite(x$d_cvp) & is.finite(x$d_pmsa) & x$d_cvp != 0 & x$d_pmsa != 0], na.rm=TRUE), 1))
}
dsc <- rbindlist(list(
  disc(d, "MIMIC-IV"),
  disc(vdb[fonte=="pulse_contour" & cond=="A_alta_risoluzione"], "VitalDB PC, full"),
  disc(vdb[fonte=="doppler" & cond=="A_alta_risoluzione"],       "VitalDB Doppler, full")))
print(dsc)
fwrite(dsc, file.path(OUT, "T7_discordanza.csv"))
cat("Questa tabella risponde alla domanda clinica: quanto spesso, usando Pmsa,\n")
cat("interpreto una variazione in modo diverso che guardando la sola CVP.\n")

## ====================== 3. BOOTSTRAP E FINESTRE COMUNI =====================
cat("\n=== 3a. Bootstrap per unita' (paziente o caso) ===\n")
boot <- function(x, idv, etichetta, B = 2000) {
  ids <- unique(x[[idv]])
  st <- function(z) {
    X <- 0.96*z$d_cvp; Y <- 0.04*z$d_map; Z <- z$cc*z$d_co; D <- X+Y+Z; vd <- var(D)
    c(S_cvp = cov(X,D)/vd, S_co = cov(Z,D)/vd,
      rho = suppressWarnings(cor(z$d_pmsa, z$d_cvp, method="spearman")))
  }
  obs <- st(x)
  rep <- replicate(B, {
    sel <- sample(ids, length(ids), replace = TRUE)
    z <- rbindlist(lapply(sel, function(i) x[get(idv) == i]))
    st(z)
  })
  data.table(coorte = etichetta, unita = length(ids),
    S_cvp = round(obs["S_cvp"],3),
    S_cvp_lo = round(quantile(rep["S_cvp",], .025, na.rm=TRUE),3),
    S_cvp_hi = round(quantile(rep["S_cvp",], .975, na.rm=TRUE),3),
    S_co = round(obs["S_co"],3),
    S_co_lo = round(quantile(rep["S_co",], .025, na.rm=TRUE),3),
    S_co_hi = round(quantile(rep["S_co",], .975, na.rm=TRUE),3),
    rho = round(obs["rho"],3),
    rho_lo = round(quantile(rep["rho",], .025, na.rm=TRUE),3),
    rho_hi = round(quantile(rep["rho",], .975, na.rm=TRUE),3))
}
bt <- rbindlist(list(
  boot(d, "stay_id", "MIMIC-IV", B),
  boot(vdb[fonte=="pulse_contour" & cond=="A_alta_risoluzione"], "caseid", "VitalDB PC, full", B),
  boot(vdb[fonte=="doppler" & cond=="A_alta_risoluzione"], "caseid", "VitalDB Doppler, full", B)))
print(bt)
fwrite(bt, file.path(OUT, "T8_bootstrap.csv"))
cat("Se gli intervalli di S_co di contorno di polso e Doppler si sovrappongono,\n")
cat("la differenza fra i due metodi non e' sostenuta dai dati: dichiararlo.\n")

cat("\n=== 3b. VitalDB: solo le finestre presenti in entrambe le condizioni ===\n")
pc <- vdb[fonte == "pulse_contour"]
comuni <- merge(pc[cond=="A_alta_risoluzione", .(caseid, ancora)],
                pc[cond=="B_degradata",        .(caseid, ancora)],
                by = c("caseid","ancora"))
pcc <- merge(pc, comuni, by = c("caseid","ancora"))
cat(sprintf("Finestre comuni: %d per condizione, %d casi\n",
            nrow(pcc)/2, uniqueN(pcc$caseid)))
app <- rbindlist(list(
  pmsa_decomp(pcc[cond=="A_alta_risoluzione"], "comuni, full"),
  pmsa_decomp(pcc[cond=="B_degradata"],        "comuni, degraded")))
print(app[, .(coorte, n, S_cvp, S_map, S_co)])
print(pcc[, .(rho = round(cor(d_pmsa, d_cvp, method="spearman"), 3),
              r2_lineare = round(summary(lm(d_pmsa ~ d_cvp))$r.squared, 3)), by = cond])
fwrite(app, file.path(OUT, "T9_finestre_comuni.csv"))

## ---- figure vettoriali per la sottomissione -------------------------------
cat("\nPer la sottomissione, salva le figure come PDF vettoriale:\n")
cat("  ggsave(file.path(FIG,'Fig1.pdf'), f1, width=5, height=4.2, device=cairo_pdf)\n")
cat("  oppure TIFF 600 dpi: ggsave(..., device='tiff', dpi=600, compression='lzw')\n")
