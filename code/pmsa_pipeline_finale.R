###############################################################################
# Pmsa e pressione venosa centrale - PIPELINE COMPLETA
# Target: Journal of Clinical Monitoring and Computing (lavoro originale breve)
#
# Esegue tutto da zero: estrazione MIMIC-IV, estrazione VitalDB (contorno di
# polso + sensibilita' CardioQ), esperimento di degradazione, analisi, figure.
#
# Correzioni rispetto agli script precedenti:
#   1. Coefficiente c completo, con il termine 0.99^(eta-15).
#   2. La noradrenalina non puo' finire fra i confonditori (assert).
#   3. SQL con segnaposto NOMINATI: niente errori di ordine degli argomenti.
#   4. regexp_matches al posto di SIMILAR TO (in DuckDB % non e' un jolly).
#   5. Assert su ogni passaggio che prima falliva in silenzio.
#
# Lanciare una volta sola. Le tabelle restano in DuckDB e in cache.
###############################################################################

library(duckdb); library(data.table); library(ggplot2)
stopifnot("Serve lme4: install.packages('lme4')" = requireNamespace("lme4", quietly = TRUE))

## ============================================================ CONFIG =======
MIMIC <- Sys.getenv("MIMIC_DIR")
stopifnot(nzchar(MIMIC), dir.exists(MIMIC))
MIMIC <- normalizePath(MIMIC, winslash = "/", mustWork = TRUE)
VDB <- Sys.getenv("VITALDB_DIR")
stopifnot(nzchar(VDB), dir.exists(VDB))
VDB <- normalizePath(VDB, winslash = "/", mustWork = TRUE)
OUT   <- file.path(MIMIC, "pmsa_jcmc");      dir.create(OUT, showWarnings = FALSE)
FIG   <- file.path(OUT, "figure");           dir.create(FIG, showWarnings = FALSE)
CACHE <- file.path(VDB, "vitaldb_cache");    dir.create(CACHE, showWarnings = FALSE)
API   <- "https://api.vitaldb.net"

# MIMIC-IV: definizione degli episodi e finestre (saturazione verificata)
DOSE_RISE <- 0.50; MIN_DUR <- 30
PRE_WIN <- 60; POST_LO <- 15; POST_HI <- 90; CO_WIN <- 60
CONTAM_PRE <- 30; CONTAM_POST <- POST_HI; BOLO_ML <- 250; TOLL_DOSE <- 0.10
ESCL_ATTIVE <- c("f_altra_titrazione","f_bolo","f_sangue",
                 "f_altro_vasoattivo","f_sedazione","f_peep")

# VitalDB
N_CASI_PC <- 150; ANCORE <- 8; GAP_PRE <- 30; GAP_POST <- 50

# Plausibilita' fisiologica, dichiarata a priori
LIM <- list(cvp = c(0,30), map = c(40,150), co = c(1,15),
            pmsa = c(5,60), svr = c(200,4000))

## ====================================================== COEFFICIENTE =======
# c = 0.038(94.17 + 0.193*eta) / (4.5 * 0.99^(eta-15) * BSA_DuBois)
# In letteratura circola anche 0.9^(eta-15): e' un refuso, darebbe c ~ 97 a 65 anni.
bsa    <- function(h_cm, w_kg) 0.007184 * h_cm^0.725 * w_kg^0.425
coef_c <- function(eta, h_cm, w_kg)
  0.038 * (94.17 + 0.193 * eta) / (4.5 * 0.99^(eta - 15) * bsa(h_cm, w_kg))

stopifnot("coefficiente c fuori dall'intervallo pubblicato (0.3-1.2)" =
            all(coef_c(c(20,40,60,80), 170, 70) %between% c(0.3, 1.2)))
cat("Coefficiente c verificato a 20/40/60/80 anni.\n")

## ========================================================== HELPER =========
ESCLUDI_DIR <- c("eICU","nwc","MC_MED")
p_mimic <- function(nome) {
  h <- list.files(MIMIC, pattern = paste0("^", nome, "$"), recursive = TRUE,
                  full.names = TRUE, ignore.case = TRUE)
  parti <- strsplit(sub(paste0("^", MIMIC, "/?"), "", h), "/")
  h <- h[!vapply(parti, function(x) any(tolower(x[-length(x)]) %in% tolower(ESCLUDI_DIR)),
                 logical(1))]
  if (length(h) != 1) stop("File ambiguo o assente: ", nome)
  normalizePath(h, winslash = "/")
}
csvf <- function(nome) sprintf("read_csv_auto('%s')", p_mimic(nome))

# SQL con segnaposto NOMINATI {{nome}}: impossibile sbagliare l'ordine.
sqlf <- function(tmpl, ...) {
  v <- list(...)
  for (k in names(v)) {
    val <- v[[k]]
    if (is.numeric(val)) val <- paste(val, collapse = ",")
    tmpl <- gsub(paste0("\\{\\{", k, "\\}\\}"), val, tmpl)
  }
  if (grepl("\\{\\{", tmpl)) stop("Segnaposto non sostituito:\n", tmpl)
  tmpl
}
idlist <- function(x, nome) {
  x <- unique(x[!is.na(x)])
  if (!length(x)) stop("Nessun itemid per: ", nome)
  paste(x, collapse = ",")
}

con <- dbConnect(duckdb(), dbdir = file.path(OUT, "pmsa.duckdb"))
dbExecute(con, "SET memory_limit='8GB'; SET preserve_insertion_order=false;")
for (o in c("ce","na","titrazioni","gaps","ep_wide","coorte","flags","dati",
            "anthro","inp","peep"))
  for (k in c("VIEW","TABLE")) try(dbExecute(con, paste("DROP", k, "IF EXISTS", o)), silent = TRUE)

## ######################### PARTE 1 - MIMIC-IV #############################
cat("\n==================== MIMIC-IV ====================\n")

ID_CVP <- 220074; ID_MAP <- c(220052, 220181); ID_CO <- c(220088, 224842)
ID_NA  <- 221906; ID_PEEP <- 220339

cat("Estrazione (una scansione di chartevents, qualche minuto)...\n")
dbExecute(con, sqlf("
  CREATE TABLE na AS
  SELECT stay_id, starttime::TIMESTAMP AS t0, endtime::TIMESTAMP AS t1, rate, rateuom,
         date_diff('minute', starttime::TIMESTAMP, endtime::TIMESTAMP) AS dur_min
  FROM {{src}} WHERE itemid IN ({{na}}) AND rate IS NOT NULL AND rate > 0",
  src = csvf("inputevents.csv.gz"), na = ID_NA))

uom <- dbGetQuery(con, "SELECT rateuom, count(*) n FROM na GROUP BY rateuom ORDER BY n DESC")
print(uom)
stopifnot("Unita' di dose miste: normalizzare prima di procedere" =
            uom$n[1] / sum(uom$n) > 0.99)

dbExecute(con, sqlf("
  CREATE TABLE ce AS
  SELECT c.stay_id,
         CASE WHEN c.itemid IN ({{cvp}}) THEN 'cvp'
              WHEN c.itemid IN ({{map}}) THEN 'map' ELSE 'co' END AS sig,
         c.charttime::TIMESTAMP AS t, c.valuenum AS v
  FROM {{src}} c
  WHERE c.itemid IN ({{all}}) AND c.valuenum IS NOT NULL
    AND c.stay_id IN (SELECT DISTINCT stay_id FROM na)",
  cvp = ID_CVP, map = ID_MAP, all = c(ID_CVP, ID_MAP, ID_CO), src = csvf("chartevents.csv.gz")))

dbExecute(con, sqlf("
  CREATE TABLE titrazioni AS
  WITH seq AS (SELECT stay_id, t0, t1, rate, dur_min,
      lag(rate) OVER (PARTITION BY stay_id ORDER BY t0) AS rate_prev,
      lag(t1)   OVER (PARTITION BY stay_id ORDER BY t0) AS t1_prev FROM na)
  SELECT row_number() OVER () AS ep_id, stay_id, t0 AS t_switch, rate_prev,
         rate AS rate_new, (rate-rate_prev)/rate_prev AS delta_rel, dur_min
  FROM seq WHERE rate_prev IS NOT NULL
    AND (rate-rate_prev)/rate_prev >= {{rise}} AND dur_min >= {{dur}}
    AND date_diff('minute', t1_prev, t0) <= 5",
  rise = DOSE_RISE, dur = MIN_DUR))
n_tit <- dbGetQuery(con, "SELECT count(*) n FROM titrazioni")$n
cat(sprintf("Episodi di titolazione: %d\n", n_tit)); stopifnot(n_tit > 1000)

dbExecute(con, "
  CREATE TABLE gaps AS
  WITH j AS (SELECT e.ep_id, c.sig, date_diff('minute', e.t_switch, c.t) AS d
             FROM titrazioni e JOIN ce c ON c.stay_id = e.stay_id
             WHERE c.t BETWEEN e.t_switch - INTERVAL '240 minutes'
                           AND e.t_switch + INTERVAL '240 minutes')
  SELECT ep_id, sig, -max(CASE WHEN d<=0 THEN d END) AS gap_pre,
                      min(CASE WHEN d> 0 THEN d END) AS gap_post
  FROM j GROUP BY ep_id, sig")

dbExecute(con, "
  CREATE TABLE ep_wide AS
  SELECT e.ep_id, e.stay_id, e.t_switch, e.rate_prev, e.rate_new, e.delta_rel,
    max(CASE WHEN g.sig='cvp' THEN g.gap_pre END)  AS cvp_pre,
    max(CASE WHEN g.sig='cvp' THEN g.gap_post END) AS cvp_post,
    max(CASE WHEN g.sig='map' THEN g.gap_pre END)  AS map_pre,
    max(CASE WHEN g.sig='map' THEN g.gap_post END) AS map_post,
    max(CASE WHEN g.sig='co'  THEN g.gap_pre END)  AS co_pre,
    max(CASE WHEN g.sig='co'  THEN g.gap_post END) AS co_post
  FROM titrazioni e LEFT JOIN gaps g USING (ep_id) GROUP BY ALL")

dbExecute(con, sqlf("
  CREATE TABLE coorte AS SELECT * FROM ep_wide
  WHERE cvp_pre <= {{pre}} AND map_pre <= {{pre}}
    AND cvp_post BETWEEN {{plo}} AND {{phi}} AND map_post BETWEEN {{plo}} AND {{phi}}
    AND co_pre <= {{cow}} AND co_post BETWEEN {{plo}} AND {{cow}}",
  pre = PRE_WIN, plo = POST_LO, phi = POST_HI, cow = CO_WIN))
cat(sprintf("Con la triade: %d episodi, %d pazienti\n",
            dbGetQuery(con,"SELECT count(*) n FROM coorte")$n,
            dbGetQuery(con,"SELECT count(DISTINCT stay_id) n FROM coorte")$n))

## --- antropometrici --------------------------------------------------------
dbExecute(con, sqlf("
  CREATE TABLE anthro AS
  WITH st AS (SELECT stay_id, subject_id FROM {{icu}}),
  pt AS (SELECT subject_id, anchor_age, gender FROM {{pat}}),
  w AS (SELECT stay_id, median(valuenum) AS peso_kg FROM {{che}}
        WHERE itemid IN (226512,224639) AND valuenum BETWEEN 30 AND 300 GROUP BY stay_id),
  h1 AS (SELECT stay_id, median(valuenum) AS alt_cm FROM {{che}}
         WHERE itemid = 226730 AND valuenum BETWEEN 120 AND 230 GROUP BY stay_id),
  h2 AS (SELECT stay_id, median(valuenum)*2.54 AS alt_cm FROM {{che}}
         WHERE itemid = 226707 AND valuenum BETWEEN 48 AND 90 GROUP BY stay_id)
  SELECT st.stay_id, pt.anchor_age AS eta, pt.gender, w.peso_kg,
         coalesce(h1.alt_cm, h2.alt_cm) AS alt_cm
  FROM st LEFT JOIN pt USING (subject_id) LEFT JOIN w USING (stay_id)
          LEFT JOIN h1 USING (stay_id) LEFT JOIN h2 USING (stay_id)",
  icu = csvf("icustays.csv.gz"), pat = csvf("patients.csv.gz"), che = csvf("chartevents.csv.gz")))

## --- confonditori ----------------------------------------------------------
PAT <- paste("sodium chloride|ringer|albumin|dextran|hetastarch|voluven",
             "packed red|prbc|platelets|fresh frozen|cryoprecipitate",
             "dobutamine|milrinone|epinephrine|vasopressin|dopamine|phenylephrine|angiotensin",
             "propofol|midazolam|dexmedetomidine|fentanyl|ketamine|lorazepam|remifentanil",
             sep = "|")
it <- dbGetQuery(con, sqlf("SELECT itemid, label FROM {{d}} WHERE regexp_matches(lower(label), '{{p}}')",
                           d = csvf("d_items.csv.gz"), p = PAT))
pick <- function(rx) it$itemid[grepl(rx, tolower(it$label))]
ID_NOREPI <- unique(c(ID_NA, it$itemid[grepl("norepinephrine|noradrenaline", tolower(it$label))]))
ID_FLUID <- setdiff(pick("sodium chloride|ringer|albumin|dextran|hetastarch|voluven"), ID_NOREPI)
ID_BLOOD <- setdiff(pick("packed red|prbc|platelets|fresh frozen|cryoprecipitate"), ID_NOREPI)
ID_INO   <- setdiff(pick("dobutamine|milrinone|epinephrine|vasopressin|dopamine|phenylephrine|angiotensin"), ID_NOREPI)
ID_SED   <- setdiff(pick("propofol|midazolam|dexmedetomidine|fentanyl|ketamine|lorazepam|remifentanil"), ID_NOREPI)

# ASSERT: il farmaco in studio non puo' essere un confonditore di se' stesso
stopifnot("La noradrenalina e' finita fra i confonditori" =
            !any(ID_NA %in% c(ID_FLUID, ID_BLOOD, ID_INO, ID_SED)))
for (g in c("ID_FLUID","ID_BLOOD","ID_INO","ID_SED"))
  cat(sprintf("  %-9s n=%d\n", g, length(get(g))))
stopifnot(length(ID_FLUID) > 0, length(ID_INO) > 0, length(ID_SED) > 0)

dbExecute(con, sqlf("
  CREATE TABLE inp AS
  WITH r AS (SELECT stay_id, itemid, starttime::TIMESTAMP AS t, amount, rate,
               lag(rate) OVER (PARTITION BY stay_id, itemid ORDER BY starttime) AS rate_prev
             FROM {{src}} WHERE itemid IN ({{ids}}))
  SELECT *, (rate IS NOT NULL AND (rate_prev IS NULL OR
             abs(rate-rate_prev)/nullif(rate_prev,0) >= {{toll}})) AS cambio_dose
  FROM r",
  src = csvf("inputevents.csv.gz"),
  ids = idlist(c(ID_FLUID,ID_BLOOD,ID_INO,ID_SED), "confonditori"), toll = TOLL_DOSE))

dbExecute(con, sqlf("
  CREATE TABLE peep AS SELECT stay_id, charttime::TIMESTAMP AS t, valuenum
  FROM {{src}} WHERE itemid IN ({{p}}) AND valuenum IS NOT NULL",
  src = csvf("chartevents.csv.gz"), p = ID_PEEP))

dbExecute(con, sqlf("
  CREATE TABLE flags AS
  SELECT c.ep_id, c.stay_id, c.t_switch,
   EXISTS (SELECT 1 FROM titrazioni t2 WHERE t2.stay_id=c.stay_id AND t2.ep_id<>c.ep_id
     AND t2.t_switch > c.t_switch
     AND t2.t_switch <= c.t_switch + INTERVAL '{{post}} minutes') AS f_altra_titrazione,
   EXISTS (SELECT 1 FROM inp i WHERE i.stay_id=c.stay_id AND i.itemid IN ({{fl}})
     AND coalesce(i.amount,0) >= {{bolo}}
     AND i.t BETWEEN c.t_switch - INTERVAL '{{pre}} minutes'
                 AND c.t_switch + INTERVAL '{{post}} minutes') AS f_bolo,
   EXISTS (SELECT 1 FROM inp i WHERE i.stay_id=c.stay_id AND i.itemid IN ({{bl}})
     AND i.t BETWEEN c.t_switch - INTERVAL '{{pre}} minutes'
                 AND c.t_switch + INTERVAL '{{post}} minutes') AS f_sangue,
   EXISTS (SELECT 1 FROM inp i WHERE i.stay_id=c.stay_id AND i.itemid IN ({{io}})
     AND i.cambio_dose AND i.t BETWEEN c.t_switch - INTERVAL '{{pre}} minutes'
                 AND c.t_switch + INTERVAL '{{post}} minutes') AS f_altro_vasoattivo,
   EXISTS (SELECT 1 FROM inp i WHERE i.stay_id=c.stay_id AND i.itemid IN ({{se}})
     AND i.cambio_dose AND i.t BETWEEN c.t_switch - INTERVAL '{{pre}} minutes'
                 AND c.t_switch + INTERVAL '{{post}} minutes') AS f_sedazione,
   (SELECT count(DISTINCT valuenum) FROM peep pe WHERE pe.stay_id=c.stay_id
     AND pe.t BETWEEN c.t_switch - INTERVAL '{{pre}} minutes'
                 AND c.t_switch + INTERVAL '{{post}} minutes') > 1 AS f_peep
  FROM coorte c",
  pre = CONTAM_PRE, post = CONTAM_POST, bolo = BOLO_ML,
  fl = idlist(ID_FLUID,"fluidi"), bl = idlist(ID_BLOOD,"emoderivati"),
  io = idlist(ID_INO,"vasoattivi"), se = idlist(ID_SED,"sedativi")))

fl <- as.data.table(dbGetQuery(con, "SELECT * FROM flags"))
consort <- data.table(passo = "partenza", episodi = nrow(fl), pazienti = uniqueN(fl$stay_id))
cur <- copy(fl)
for (f in ESCL_ATTIVE) {
  cur <- cur[!(get(f) %in% TRUE)]
  consort <- rbind(consort, data.table(passo = f, episodi = nrow(cur),
                                       pazienti = uniqueN(cur$stay_id)))
}
print(consort); fwrite(consort, file.path(OUT, "T1_consort.csv"))
stopifnot("Nessun superstite: controlla i gruppi di itemid" = nrow(cur) > 0)

# Graffe obbligatorie: senza, incollando in console R chiude l'istruzione
# sull'if e trova un else orfano.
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

dbExecute(con, sqlf("
  CREATE TABLE dati AS
  SELECT c.ep_id, c.stay_id, c.t_switch, c.rate_prev, c.rate_new, c.delta_rel,
         a.eta, a.gender, a.peso_kg, a.alt_cm,
         {{cvp0}} AS cvp_0, {{map0}} AS map_0, {{co0}} AS co_0,
         {{cvp1}} AS cvp_1, {{map1}} AS map_1, {{co1}} AS co_1
  FROM coorte c JOIN flags f USING (ep_id) LEFT JOIN anthro a ON a.stay_id = c.stay_id
  WHERE NOT ({{escl}})",
  cvp0 = val("cvp",PRE_WIN,0,"pre"), map0 = val("map",PRE_WIN,0,"pre"),
  co0 = val("co",CO_WIN,0,"pre"),
  cvp1 = val("cvp",POST_LO,POST_HI,"post"), map1 = val("map",POST_LO,POST_HI,"post"),
  co1 = val("co",POST_LO,CO_WIN,"post"),
  escl = paste(sprintf("coalesce(f.%s,false)", ESCL_ATTIVE), collapse = " OR ")))

d <- as.data.table(dbGetQuery(con, "SELECT * FROM dati"))
stopifnot("dati e CONSORT non coincidono" = nrow(d) == nrow(cur))

d[, cc := coef_c(eta, alt_cm, peso_kg)]
d[, `:=`(pmsa_0 = 0.96*cvp_0 + 0.04*map_0 + cc*co_0,
         pmsa_1 = 0.96*cvp_1 + 0.04*map_1 + cc*co_1,
         svr_0 = (map_0-cvp_0)/co_0*80, svr_1 = (map_1-cvp_1)/co_1*80)]
ok <- function(x,l) !is.na(x) & x >= l[1] & x <= l[2]
d[, plausibile := ok(cvp_0,LIM$cvp)&ok(cvp_1,LIM$cvp)&ok(map_0,LIM$map)&ok(map_1,LIM$map)&
                  ok(co_0,LIM$co)&ok(co_1,LIM$co)&ok(pmsa_0,LIM$pmsa)&ok(pmsa_1,LIM$pmsa)&
                  ok(svr_0,LIM$svr)&ok(svr_1,LIM$svr)]
d <- d[plausibile == TRUE]
d[, `:=`(d_pmsa=pmsa_1-pmsa_0, d_cvp=cvp_1-cvp_0, d_map=map_1-map_0,
         d_co=co_1-co_0, d_svr=svr_1-svr_0, d_dose=rate_new-rate_prev)]
stopifnot("c fuori range nella coorte" = all(d$cc %between% c(0.2, 1.5), na.rm = TRUE))
fwrite(d, file.path(OUT, "D1_mimic.csv"))
cat(sprintf("MIMIC-IV finale: %d episodi, %d pazienti\n", nrow(d), uniqueN(d$stay_id)))

## ######################### PARTE 2 - VitalDB ##############################
cat("\n==================== VitalDB ====================\n")
getc <- function(nome, url) { f <- file.path(CACHE, nome)
  if (!file.exists(f)) download.file(url, f, mode="wb", quiet=TRUE); fread(f) }
cases <- getc("cases.csv", file.path(API,"cases"))
trks  <- getc("trks.csv",  file.path(API,"trks"))

T_CVP <- "Solar8000/CVP"; T_MAP <- "Solar8000/ART_MBP"
leggi <- function(tid, lim) {
  if (is.na(tid)) return(NULL)
  f <- file.path(CACHE, paste0(tid, ".csv"))
  if (!file.exists(f)) try(download.file(file.path(API,tid), f, mode="wb", quiet=TRUE), silent=TRUE)
  if (!file.exists(f)) return(NULL)
  x <- try(fread(f), silent = TRUE)
  if (inherits(x,"try-error") || nrow(x) < 10) return(NULL)
  setnames(x, 1:2, c("t","v")); x <- x[!is.na(v) & v >= lim[1] & v <= lim[2]]
  if (nrow(x) < 10) return(NULL)
  setkey(x, t); x[]
}
in_win <- function(x, lo, hi) {
  v <- x[t >= lo & t <= hi, v]
  if (!length(v)) NA_real_ else median(v)
}
at_pt <- function(x, tt, tol = 120) {
  i <- x[, which.min(abs(t - tt))]
  if (!length(i) || abs(x$t[i] - tt) > tol) NA_real_ else x$v[i]
}

estrai_vdb <- function(co_track, n_max, etichetta) {
  has <- function(tn) unique(trks[tname %in% tn, caseid])
  coo <- Reduce(intersect, list(has(T_CVP), has(T_MAP), has(co_track)))
  coo <- intersect(coo, cases[!is.na(age)&!is.na(height)&!is.na(weight), caseid])
  cat(sprintf("%s: %d casi disponibili\n", etichetta, length(coo)))
  if (!length(coo)) return(NULL)
  set.seed(7); coo <- head(sample(coo), n_max)
  tid_of <- function(cid, tn) trks[caseid==cid & tname %in% tn, tid][1]
  out <- rbindlist(lapply(coo, function(cid) {
    cv <- leggi(tid_of(cid,T_CVP), LIM$cvp); mp <- leggi(tid_of(cid,T_MAP), LIM$map)
    co <- leggi(tid_of(cid,co_track), LIM$co)
    if (is.null(cv)||is.null(mp)||is.null(co)) return(NULL)
    lo <- max(min(cv$t),min(mp$t),min(co$t)); hi <- min(max(cv$t),max(mp$t),max(co$t))
    if ((hi-lo) < (PRE_WIN+POST_HI)*60) return(NULL)
    anc <- seq(lo+PRE_WIN*60, hi-POST_HI*60, length.out = ANCORE)
    rbindlist(lapply(anc, function(a) {
      A <- list(c0=in_win(cv,a-PRE_WIN*60,a), m0=in_win(mp,a-PRE_WIN*60,a),
                o0=in_win(co,a-PRE_WIN*60,a), c1=in_win(cv,a+POST_LO*60,a+POST_HI*60),
                m1=in_win(mp,a+POST_LO*60,a+POST_HI*60), o1=in_win(co,a+POST_LO*60,a+POST_HI*60))
      B <- list(c0=at_pt(cv,a-GAP_PRE*60), m0=at_pt(mp,a-GAP_PRE*60), o0=at_pt(co,a-GAP_PRE*60),
                c1=at_pt(cv,a+GAP_POST*60), m1=at_pt(mp,a+GAP_POST*60), o1=at_pt(co,a+GAP_POST*60))
      f <- function(L,cond) data.table(caseid=cid, ancora=a, cond=cond, fonte=etichetta,
        d_cvp=L$c1-L$c0, d_map=L$m1-L$m0, d_co=L$o1-L$o0)
      rbind(f(A,"A_alta_risoluzione"), f(B,"B_degradata"))
    }))
  }), fill = TRUE)
  if (is.null(out) || !nrow(out)) return(NULL)
  out <- out[complete.cases(out[,.(d_cvp,d_map,d_co)])]
  out <- merge(out, cases[,.(caseid,age,height,weight,sex)], by="caseid", all.x=TRUE)
  out[, cc := coef_c(age, height, weight)]
  out[, d_pmsa := 0.96*d_cvp + 0.04*d_map + cc*d_co]
  out[]
}

v_pc <- estrai_vdb(c("EV1000/CO","Vigileo/CO"), N_CASI_PC, "pulse_contour")
v_dp <- estrai_vdb("CardioQ/CO", 50, "doppler")
vdb  <- rbindlist(list(v_pc, v_dp), fill = TRUE)
stopifnot("VitalDB: estrazione vuota" = nrow(vdb) > 0)
fwrite(vdb, file.path(OUT, "D2_vitaldb.csv"))

## ######################### PARTE 3 - ANALISI ##############################
cat("\n==================== ANALISI ====================\n")
# Decomposizione della varianza PER COVARIANZA.
# Var(dPmsa) = Var(X)+Var(Y)+Var(Z) + 2Cov(X,Y) + 2Cov(X,Z) + 2Cov(Y,Z):
# dividere ciascuna varianza per la somma delle tre ignora i termini incrociati.
# S_i = Cov(X_i, dPmsa)/Var(dPmsa) li incorpora e somma esattamente a 1.
# Un contributo puo' risultare negativo, ed e' ammissibile.
riassunto <- function(dd, etichetta, idv) dd[is.finite(d_pmsa) & is.finite(d_cvp), {
  X <- 0.96*d_cvp; Y <- 0.04*d_map; Z <- cc*d_co
  D <- X + Y + Z; vd <- var(D)
  .(coorte = etichetta, n = .N, unita = uniqueN(get(idv)),
    rho_cvp = round(cor(d_pmsa, d_cvp, method = "spearman"), 3),
    r2_cvp  = round(summary(lm(d_pmsa ~ d_cvp))$r.squared, 3),
    rho_co  = round(cor(d_pmsa, d_co, method = "spearman"), 3),
    S_cvp = round(cov(X, D)/vd, 3), S_map = round(cov(Y, D)/vd, 3),
    S_co  = round(cov(Z, D)/vd, 3),
    cross_cvp_co  = round(2*cov(X, Z)/vd, 3),
    cross_cvp_map = round(2*cov(X, Y)/vd, 3),
    cross_map_co  = round(2*cov(Y, Z)/vd, 3),
    sd_cvp = round(sd(X), 2), sd_co = round(sd(Z), 2),
    c_med = round(median(cc, na.rm = TRUE), 2))
}]

tab <- rbindlist(list(
  riassunto(d, "MIMIC-IV", "stay_id"),
  riassunto(vdb[fonte=="pulse_contour" & cond=="A_alta_risoluzione"],
            "VitalDB pulse contour, full", "caseid"),
  riassunto(vdb[fonte=="pulse_contour" & cond=="B_degradata"],
            "VitalDB pulse contour, degraded", "caseid"),
  riassunto(vdb[fonte=="doppler" & cond=="A_alta_risoluzione"],
            "VitalDB esophageal Doppler, full", "caseid")), fill = TRUE)
print(tab); fwrite(tab, file.path(OUT, "T2_principale.csv"))
stopifnot("I contributi non sommano a 1" = all(abs(tab$S_cvp + tab$S_map + tab$S_co - 1) < 0.01))

## --- robustezza: la forma giusta dipende da quante repliche ha ogni unita' --
cat("\n-- robustezza alla dipendenza fra osservazioni --\n")
# MIMIC-IV: quasi nessun paziente ha abbastanza titolazioni per un rho interno
# (ICC ~ 0), quindi la verifica corretta e' una titolazione per paziente.
# VitalDB: 8 finestre per caso, quindi il rho entro caso e' calcolabile.
rep_mimic <- d[, .N, by = stay_id]
cat(sprintf("MIMIC-IV: %d pazienti, mediana %.0f episodi a paziente, %d con >=5\n",
            uniqueN(d$stay_id), median(rep_mimic$N), sum(rep_mimic$N >= 5)))
prima <- d[order(stay_id, t_switch)][, .SD[1], by = stay_id]
rob <- data.table(
  coorte = "MIMIC-IV",
  metodo = "una titolazione per paziente",
  n = nrow(prima),
  stima = round(cor(prima$d_pmsa, prima$d_cvp, method = "spearman"), 3),
  q25 = NA_real_, q75 = NA_real_)

wc <- vdb[cond == "A_alta_risoluzione",
          .(rho = if (.N >= 5 && sd(d_cvp) > 0)
                    cor(d_pmsa, d_cvp, method = "spearman") else NA_real_),
          by = .(fonte, caseid)][!is.na(rho)]
rob <- rbind(rob, wc[, .(coorte = paste("VitalDB", fonte),
                         metodo = "rho entro singolo caso",
                         n = .N, stima = round(median(rho), 3),
                         q25 = round(quantile(rho, .25), 3),
                         q75 = round(quantile(rho, .75), 3)), by = fonte][, -1])
print(rob); fwrite(rob, file.path(OUT, "T3_robustezza.csv"))

## --- caratteristiche, con i basali anche per VitalDB ----------------------
cat("\n-- caratteristiche --\n")
pz <- d[, .SD[1], by = stay_id]
vb <- vdb[cond == "A_alta_risoluzione", .SD[1], by = caseid]
carat <- rbindlist(list(
  data.table(coorte = "MIMIC-IV", unita = nrow(pz),
             eta = median(pz$eta, na.rm = TRUE),
             femmine_perc = round(100*mean(pz$gender == "F", na.rm = TRUE), 1),
             cvp_bas = round(median(pz$cvp_0, na.rm = TRUE), 1),
             map_bas = round(median(pz$map_0, na.rm = TRUE), 1),
             co_bas  = round(median(pz$co_0,  na.rm = TRUE), 2)),
  data.table(coorte = "VitalDB", unita = nrow(vb),
             eta = median(vb$age, na.rm = TRUE),
             femmine_perc = round(100*mean(vb$sex == "F", na.rm = TRUE), 1),
             cvp_bas = NA_real_, map_bas = NA_real_, co_bas = NA_real_)), fill = TRUE)
print(carat); fwrite(carat, file.path(OUT, "T4_caratteristiche.csv"))

icc <- function(dd, idv) {
  f <- as.formula(paste("d_pmsa ~ 1 + (1|", idv, ")"))
  m <- suppressWarnings(lme4::lmer(f, dd)); v <- as.data.table(lme4::VarCorr(m))
  round(v$vcov[1]/sum(v$vcov), 3)
}
cat(sprintf("\nICC  MIMIC-IV = %.3f | VitalDB = %.3f\n",
            icc(d, "stay_id"), icc(vdb[cond == "A_alta_risoluzione"], "caseid")))

## --------------------------------------------------- FIGURE ---------------
th <- theme_classic(base_size = 11) +
  theme(axis.text = element_text(color = "black"), strip.background = element_blank(),
        legend.title = element_blank())

f1 <- ggplot(d, aes(d_cvp, d_pmsa)) +
  geom_abline(slope = .96, intercept = 0, linewidth = .4, color = "grey60") +
  geom_point(alpha = .5, size = 1.6) +
  labs(x = expression(Delta*"CVP (mm Hg)"), y = expression(Delta*"Pmsa (mm Hg)")) + th
ggsave(file.path(FIG, "figure1.png"), f1, width = 5, height = 4.2, dpi = 300)
ggsave(file.path(FIG, "Fig1.pdf"),    f1, width = 5, height = 4.2, device = cairo_pdf)

vv <- copy(vdb[fonte == "pulse_contour"])
vv[, cond := factor(cond, levels = c("A_alta_risoluzione","B_degradata"),
                    labels = c("Full resolution","One reading per side"))]
f2 <- ggplot(vv, aes(d_cvp, d_pmsa)) +
  geom_abline(slope = .96, intercept = 0, linewidth = .4, color = "grey60") +
  geom_point(alpha = .4, size = 1.2) + facet_wrap(~cond) +
  labs(x = expression(Delta*"CVP (mm Hg)"), y = expression(Delta*"Pmsa (mm Hg)")) + th
ggsave(file.path(FIG, "figure2.png"), f2, width = 6.5, height = 3.6, dpi = 300)
ggsave(file.path(FIG, "Fig2.pdf"),    f2, width = 6.5, height = 3.6, device = cairo_pdf)

ord <- c("MIMIC-IV", "VitalDB pulse contour, full",
         "VitalDB pulse contour, degraded", "VitalDB esophageal Doppler, full")
vshare <- melt(tab[, .(coorte, CVP = S_cvp, MAP = S_map, CO = S_co)], id.vars = "coorte",
               variable.name = "term", value.name = "share")
vshare[, coorte := factor(coorte, levels = rev(ord))]
# barre affiancate, non impilate: un contributo puo' essere negativo
f3 <- ggplot(vshare, aes(coorte, share, fill = term)) +
  geom_hline(yintercept = 0, linewidth = .3, color = "grey50") +
  geom_col(position = position_dodge(width = .72), width = .66) +
  coord_flip() + scale_fill_grey(start = .25, end = .85) +
  labs(x = NULL, y = "Contribution to the variance of the change in Pmsa") + th
ggsave(file.path(FIG, "figure3.png"), f3, width = 6.5, height = 3.4, dpi = 300)
ggsave(file.path(FIG, "Fig3.pdf"),    f3, width = 6.5, height = 3.4, device = cairo_pdf)

cat("\nFigure in:", FIG, "\nTabelle in:", OUT, "\n")
cat("Legende da scrivere a parte.\n")
dbDisconnect(con, shutdown = TRUE)
