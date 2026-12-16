###############################################################################
# Pmsa v7 - propaga la decomposizione per covarianza a tutto il lavoro
#
# 1. Leave-one-out sulle esclusioni, ricalcolato con S_i = Cov(X_i, dPmsa)/Var(dPmsa)
#    (la Tabella 3 usava ancora le varianze individuali).
# 2. Figura 3 ridisegnata: con un contributo negativo le barre impilate non
#    sono leggibili, quindi barre affiancate con linea allo zero.
# 3. Intervallo bootstrap per rho anche nella condizione degradata.
# 4. Denominatore della discordanza direzionale, dichiarato.
#
# Richiede: tabelle DuckDB della pipeline + D1_mimic.csv e D2_vitaldb.csv
###############################################################################

library(duckdb); library(data.table); library(ggplot2)
set.seed(20261216)

MIMIC <- Sys.getenv("MIMIC_DIR")
stopifnot(nzchar(MIMIC), dir.exists(MIMIC))
MIMIC <- normalizePath(MIMIC, winslash = "/", mustWork = TRUE)
OUT   <- file.path(MIMIC, "pmsa_jcmc")
FIG   <- file.path(OUT, "figure")
B     <- 2000

PRE_WIN <- 60; POST_LO <- 15; POST_HI <- 90; CO_WIN <- 60
ESCL <- c("f_altra_titrazione","f_bolo","f_sangue",
          "f_altro_vasoattivo","f_sedazione","f_peep")
LIM <- list(cvp=c(0,30), map=c(40,150), co=c(1,15), pmsa=c(5,60), svr=c(200,4000))
bsa    <- function(h,w) 0.007184 * h^0.725 * w^0.425
coef_c <- function(eta,h,w) 0.038*(94.17+0.193*eta)/(4.5*0.99^(eta-15)*bsa(h,w))

# contributi per covarianza: sommano a 1 per costruzione
contrib <- function(x) {
  X <- 0.96*x$d_cvp; Y <- 0.04*x$d_map; Z <- x$cc*x$d_co
  D <- X + Y + Z; vd <- var(D)
  list(S_cvp = cov(X,D)/vd, S_map = cov(Y,D)/vd, S_co = cov(Z,D)/vd,
       vecchia_cvp = var(X)/(var(X)+var(Y)+var(Z)),
       vecchia_co  = var(Z)/(var(X)+var(Y)+var(Z)))
}

## ===================== 1. LEAVE-ONE-OUT, DECOMPOSIZIONE CORRETTA ===========
con <- dbConnect(duckdb(), dbdir = file.path(OUT, "pmsa.duckdb"))
stopifnot("Mancano le tabelle: lancia prima la pipeline" =
            all(c("coorte","flags","ce","anthro") %in% dbListTables(con)))

val <- function(sig, lo, hi, side) {
  if (side == "pre") {
    sprintf("(SELECT median(v) FROM ce x WHERE x.stay_id=c.stay_id AND x.sig='%s'
              AND x.t BETWEEN c.t_switch - INTERVAL '%d minutes' AND c.t_switch)", sig, lo)
  } else {
    sprintf("(SELECT median(v) FROM ce x WHERE x.stay_id=c.stay_id AND x.sig='%s'
              AND x.t BETWEEN c.t_switch + INTERVAL '%d minutes'
                          AND c.t_switch + INTERVAL '%d minutes')", sig, lo, hi)
  }
}

estrai <- function(escl_attive) {
  filtro <- if (!length(escl_attive)) "FALSE"
            else paste(sprintf("coalesce(f.%s,false)", escl_attive), collapse = " OR ")
  x <- as.data.table(dbGetQuery(con, sprintf("
    SELECT c.ep_id, c.stay_id, a.eta, a.peso_kg, a.alt_cm,
           %s AS cvp_0, %s AS map_0, %s AS co_0,
           %s AS cvp_1, %s AS map_1, %s AS co_1
    FROM coorte c JOIN flags f USING (ep_id)
    LEFT JOIN anthro a ON a.stay_id = c.stay_id WHERE NOT (%s)",
    val("cvp",PRE_WIN,0,"pre"), val("map",PRE_WIN,0,"pre"), val("co",CO_WIN,0,"pre"),
    val("cvp",POST_LO,POST_HI,"post"), val("map",POST_LO,POST_HI,"post"),
    val("co",POST_LO,CO_WIN,"post"), filtro)))
  x[, cc := coef_c(eta, alt_cm, peso_kg)]
  x[, `:=`(pmsa_0 = 0.96*cvp_0 + 0.04*map_0 + cc*co_0,
           pmsa_1 = 0.96*cvp_1 + 0.04*map_1 + cc*co_1,
           svr_0 = (map_0-cvp_0)/co_0*80, svr_1 = (map_1-cvp_1)/co_1*80)]
  ok <- function(v,l) !is.na(v) & v >= l[1] & v <= l[2]
  x <- x[ok(cvp_0,LIM$cvp)&ok(cvp_1,LIM$cvp)&ok(map_0,LIM$map)&ok(map_1,LIM$map)&
         ok(co_0,LIM$co)&ok(co_1,LIM$co)&ok(pmsa_0,LIM$pmsa)&ok(pmsa_1,LIM$pmsa)&
         ok(svr_0,LIM$svr)&ok(svr_1,LIM$svr)]
  x[, `:=`(d_pmsa=pmsa_1-pmsa_0, d_cvp=cvp_1-cvp_0, d_map=map_1-map_0, d_co=co_1-co_0)]
  x[]
}

riga <- function(escl, etichetta) {
  x <- estrai(escl); if (nrow(x) < 10) return(NULL)
  k <- contrib(x)
  data.table(analisi = etichetta, episodi = nrow(x), pazienti = uniqueN(x$stay_id),
             rho = round(cor(x$d_pmsa, x$d_cvp, method="spearman"), 3),
             S_cvp = round(k$S_cvp,3), S_map = round(k$S_map,3), S_co = round(k$S_co,3),
             quota_atriale = round(median(0.96*x$cvp_0/x$pmsa_0, na.rm=TRUE), 3))
}

cat("\n=== 1. Leave-one-out con decomposizione per covarianza ===\n")
sens <- rbindlist(list(
  riga(ESCL, "All (primary)"),
  riga(character(0), "None (plausibility limits still applied)"),
  rbindlist(lapply(ESCL, function(e) riga(setdiff(ESCL, e), paste("All except", e))))))
print(sens)
stopifnot("Le quote non sommano a 1" = all(abs(sens$S_cvp+sens$S_map+sens$S_co-1) < 0.01))
fwrite(sens, file.path(OUT, "T4_sensibilita_corretta.csv"))
dbDisconnect(con, shutdown = TRUE)

## ===================== 2. FIGURA 3 RIDISEGNATA =============================
cat("\n=== 2. Figura 3 ===\n")
d   <- fread(file.path(OUT, "D1_mimic.csv"))
vdb <- fread(file.path(OUT, "D2_vitaldb.csv"))
gruppi <- list(
  "MIMIC-IV" = d,
  "VitalDB pulse contour, full" = vdb[fonte=="pulse_contour" & cond=="A_alta_risoluzione"],
  "VitalDB pulse contour, degraded" = vdb[fonte=="pulse_contour" & cond=="B_degradata"],
  "VitalDB esophageal Doppler, full" = vdb[fonte=="doppler" & cond=="A_alta_risoluzione"])
cc3 <- rbindlist(lapply(names(gruppi), function(n) {
  k <- contrib(gruppi[[n]])
  data.table(coorte = n, term = c("CVP","MAP","CO"),
             share = c(k$S_cvp, k$S_map, k$S_co))
}))
cc3[, coorte := factor(coorte, levels = rev(names(gruppi)))]
cc3[, term := factor(term, levels = c("CVP","MAP","CO"))]
print(dcast(cc3, coorte ~ term, value.var = "share"))

# barre affiancate: con un contributo negativo le impilate non sono leggibili
f3 <- ggplot(cc3, aes(coorte, share, fill = term)) +
  geom_hline(yintercept = 0, linewidth = .3, color = "grey50") +
  geom_col(position = position_dodge(width = .72), width = .66) +
  coord_flip() + scale_fill_grey(start = .25, end = .85) +
  labs(x = NULL, y = "Contribution to the variance of the change in Pmsa") +
  theme_classic(base_size = 11) +
  theme(axis.text = element_text(color = "black"), legend.title = element_blank())
ggsave(file.path(FIG, "figure3.png"), f3, width = 6.5, height = 3.4, dpi = 300)
ggsave(file.path(FIG, "Fig3.pdf"),    f3, width = 6.5, height = 3.4, device = cairo_pdf)
cat("Figura 3 salvata in PNG e PDF vettoriale.\n")

## ===================== 3. BOOTSTRAP CONDIZIONE DEGRADATA ===================
cat("\n=== 3. rho con intervallo, condizione degradata ===\n")
boot_rho <- function(x, idv, B = 2000) {
  ids <- unique(x[[idv]])
  obs <- cor(x$d_pmsa, x$d_cvp, method = "spearman")
  rep <- replicate(B, {
    sel <- sample(ids, length(ids), replace = TRUE)
    z <- rbindlist(lapply(sel, function(i) x[get(idv) == i]))
    suppressWarnings(cor(z$d_pmsa, z$d_cvp, method = "spearman"))
  })
  c(rho = round(obs,3), lo = round(quantile(rep,.025,na.rm=TRUE),3),
    hi = round(quantile(rep,.975,na.rm=TRUE),3))
}
print(rbind(
  degradata = boot_rho(vdb[fonte=="pulse_contour" & cond=="B_degradata"], "caseid", B)))

## ===================== 4. DENOMINATORE DELLA DISCORDANZA ===================
cat("\n=== 4. Discordanza direzionale: denominatore esplicito ===\n")
den <- function(x, etichetta) {
  valid <- x$d_cvp != 0 & x$d_pmsa != 0 & is.finite(x$d_cvp) & is.finite(x$d_pmsa)
  disc  <- sign(x$d_pmsa) != sign(x$d_cvp) & valid
  data.table(coorte = etichetta, finestre_totali = nrow(x),
             escluse_zero = sum(!valid), denominatore = sum(valid),
             discordanti = sum(disc),
             perc = round(100*sum(disc)/sum(valid), 1))
}
dd <- rbindlist(list(
  den(d, "MIMIC-IV"),
  den(vdb[fonte=="pulse_contour" & cond=="A_alta_risoluzione"], "VitalDB PC, full"),
  den(vdb[fonte=="doppler" & cond=="A_alta_risoluzione"], "VitalDB Doppler, full")))
print(dd)
fwrite(dd, file.path(OUT, "T5_discordanza_denominatore.csv"))

cat("\nFigure vettoriali per le altre: ripeti ggsave con device = cairo_pdf.\n")
