# =====================================================================
# SMSB - Rapport pratique individuel
# Modèle de distribution d'espèce : Syntrichia norvegica (bryophyte)
# Préalpes vaudoises (données RECHALP), climat actuel vs 2070-2099
# Modèles : GLM (stepAIC, termes quadratiques), GAM, Random Forest + ensemble
# Validation : validation croisée répétée (k-fold), AUC et TSS
# =====================================================================
# Paquets : terra, mgcv, randomForest, pROC, MASS
# Dossiers attendus : ./env (rasters) et ./data (fichier espèce)
# =====================================================================

library(terra); library(mgcv); library(randomForest); library(pROC); library(MASS)
set.seed(42)
dir.create("out", showWarnings = FALSE)

## ---------------------------------------------------------------
## 1. DONNÉES ESPÈCE
## ---------------------------------------------------------------
sp <- read.table("data/Syntrichia_norvegica.txt", header = TRUE)
names(sp)[names(sp) == "resp"] <- "pres"
cat("Placettes:", nrow(sp), "| présences:", sum(sp$pres), "\n")

## ---------------------------------------------------------------
## 2. PRÉDICTEURS
## ---------------------------------------------------------------
# Climatiques (ont une projection future) et non climatiques (édaphiques r/f/h/n = pH, humidité,
# humus, nutriments ; topographie ; occupation du sol) : gardés constants dans le futur
clim_cand <- c("bio1","bio2","bio3","bio4","bio5","bio6","bio7","bio8","bio9","bio10",
               "bio11","bio12","bio13","bio14","bio15","bio16","bio17","bio18","bio19",
               "gdd3","etp")
stat_files <- c(slope = "slope_mean2m.tif", twi = "twi25ss.tif",
                srad = "srad_mean_060708_summer.tif", forest = "forestaggr_100.tif",
                dist_river = "distRiver.tif",
                soil_ph = "r.tif", soil_moist = "f.tif", soil_humus = "h.tif", soil_nutr = "n.tif")

env_now <- rast(c(paste0("env/", clim_cand, "_19812010.tif"),
                  paste0("env/", stat_files)))
names(env_now) <- c(clim_cand, names(stat_files))

pts <- vect(sp, geom = c("x", "y"), crs = crs(env_now))
dat <- cbind(sp[, "pres", drop = FALSE], extract(env_now, pts, ID = FALSE))
dat <- na.omit(dat)

## Sélection par corrélation (|r| < 0.7) : on part de variables écologiquement
## pertinentes (ordre de priorité) et on garde une variable seulement si elle
## n'est pas corrélée aux déjà retenues.
prio <- c("bio6","bio5","bio12","gdd3","bio15","soil_ph","soil_moist","soil_humus","soil_nutr",
          "slope","twi","srad","forest","dist_river")
cm <- cor(dat[, prio], method = "spearman")
keep <- character()
for (v in prio) if (all(abs(cm[v, keep]) < 0.7)) keep <- c(keep, v)
cat("Prédicteurs retenus:", keep, "\n")
write.csv(round(cor(dat[, c(clim_cand, names(stat_files))], method = "spearman"), 2),
          "out/correlation_matrix.csv")

## ---------------------------------------------------------------
## 3. FONCTIONS DE MODÈLES
## ---------------------------------------------------------------
quad_formula <- function(vars) as.formula(paste("pres ~", paste(c(vars,
                  paste0("I(", vars, "^2)")), collapse = " + ")))
gam_formula  <- function(vars) as.formula(paste("pres ~", paste0("s(", vars, ", k=4)", collapse = " + ")))

fit_glm <- function(d) {
  full <- do.call(glm, list(quad_formula(keep), data = d, family = binomial))
  suppressWarnings(stepAIC(full, direction = "both", trace = 0))
}
fit_gam <- function(d) gam(gam_formula(keep), data = d, family = binomial, select = TRUE)
fit_rf  <- function(d) randomForest(x = d[, keep], y = factor(d$pres), ntree = 500,
                                    nodesize = 5)
pred <- function(m, nd, type) {
  if (type == "rf") predict(m, nd[, keep], type = "prob")[, "1"]
  else as.numeric(predict(m, nd, type = "response"))
}

## TSS maximal et seuil associé
best_thr <- function(obs, p) {
  th <- seq(0.01, 0.99, 0.01)
  tss <- sapply(th, function(t) {
    sens <- mean(p[obs == 1] >= t); spec <- mean(p[obs == 0] < t); sens + spec - 1 })
  c(thr = th[which.max(tss)], tss = max(tss))
}

boyce <- function(obs, p, nclass = 100, win = 0.1) {   # indice de Boyce continu (Hirzel et al. 2006)
  rng <- range(p); w <- win * diff(rng); lo <- seq(rng[1], rng[2] - w, length.out = nclass); hi <- lo + w
  pp <- p[obs == 1]
  Fr <- sapply(seq_along(lo), function(i) { P <- mean(pp >= lo[i] & pp <= hi[i]); E <- mean(p >= lo[i] & p <= hi[i]); if (E > 0) P / E else NA })
  ok <- !is.na(Fr); suppressWarnings(cor((lo + hi)[ok] / 2, Fr[ok], method = "spearman")) }

## ---------------------------------------------------------------
## 4. VALIDATION CROISÉE RÉPÉTÉE (5-fold x 10 répétitions)
## ---------------------------------------------------------------
K <- 5; REP <- 10
res <- list()
oof <- matrix(NA, nrow(dat), REP)   # prédictions hors-échantillon de l'ensemble
for (r in 1:REP) {
  fold <- sample(rep(1:K, length.out = nrow(dat)))
  for (k in 1:K) {
    tr <- dat[fold != k, ]; te <- dat[fold == k, ]
    m <- list(glm = fit_glm(tr), gam = fit_gam(tr), rf = fit_rf(tr))
    p <- list(glm = pred(m$glm, te, "glm"), gam = pred(m$gam, te, "gam"),
              rf = pred(m$rf, te, "rf"))
    ptr <- list(glm = pred(m$glm, tr, "glm"), gam = pred(m$gam, tr, "gam"),
                rf = pred(m$rf, tr, "rf"))
    auc_tr <- sapply(ptr, function(x) as.numeric(auc(tr$pres, x, quiet = TRUE)))
    w <- auc_tr / sum(auc_tr)                       # poids = AUC (ensemble)
    p$ens <- p$glm * w["glm"] + p$gam * w["gam"] + p$rf * w["rf"]
    ptr$ens <- ptr$glm * w["glm"] + ptr$gam * w["gam"] + ptr$rf * w["rf"]
    oof[fold == k, r] <- p$ens
    for (nm in names(p)) {
      thr <- best_thr(tr$pres, ptr[[nm]])["thr"]    # seuil calibré sur l'entraînement
      sens <- mean(p[[nm]][te$pres == 1] >= thr); spec <- mean(p[[nm]][te$pres == 0] < thr)
      res[[length(res) + 1]] <- data.frame(rep = r, fold = k, model = nm,
        AUC = as.numeric(auc(te$pres, p[[nm]], quiet = TRUE)),
        TSS = sens + spec - 1, sens = sens, spec = spec,
        Boyce = boyce(te$pres, p[[nm]]), Brier = mean((p[[nm]] - te$pres)^2))
    }
  }
  cat("répétition", r, "/", REP, "\n")
}
cv <- do.call(rbind, res)
summ <- aggregate(cbind(AUC, TSS, sens, spec, Boyce, Brier) ~ model, cv, function(x) c(mean = mean(x), sd = sd(x)))
summ <- do.call(data.frame, summ)
print(round(summ[, -1], 3)); rownames(summ) <- summ$model
write.csv(summ, "out/cv_performance.csv", row.names = FALSE)

png("out/fig_cv_performance.png", 1600, 800, res = 200); par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
cvp <- cv; cvp$model <- factor(cvp$model, levels = c("glm", "gam", "rf", "ens"), labels = c("GLM", "GAM", "RF", "Ensemble"))
boxplot(AUC ~ model, cvp, xlab = "Model", ylab = "AUC (cross-validation)", main = "AUC", col = "grey85")
boxplot(TSS ~ model, cvp, xlab = "Model", ylab = "TSS (cross-validation)", main = "TSS", col = "grey85")
dev.off()

## ---------------------------------------------------------------
## 5. MODÈLES FINAUX (toutes les données) + ensemble
## ---------------------------------------------------------------
mf <- list(glm = fit_glm(dat), gam = fit_gam(dat), rf = fit_rf(dat))
sink("out/final_glm_summary.txt"); print(summary(mf$glm)); print(summary(mf$gam)); sink()
auc_fit <- sapply(names(mf), function(n) as.numeric(auc(dat$pres, pred(mf[[n]], dat, n), quiet = TRUE)))
w <- c(glm = unname(summ["glm", "AUC.mean"]), gam = unname(summ["gam", "AUC.mean"]),
       rf = unname(summ["rf", "AUC.mean"])); w <- w / sum(w)   # poids basés sur AUC en CV
# seuil (TSS max) calculé sur les prédictions de validation croisée (évite le surajustement du RF)
thr_ens <- best_thr(dat$pres, rowMeans(oof)); print(thr_ens)
write.csv(data.frame(model = names(auc_fit), AUC_fit = auc_fit, weight = w), "out/final_fit_weights.csv", row.names = FALSE)

## courbes de réponse (GLM, autres variables à la médiane)
png("out/fig_response_curves.png", 600 * length(keep), 700, res = 150)
par(mfrow = c(1, length(keep)), mar = c(4, 4, 1, 1))
med <- as.data.frame(lapply(dat[, keep], median))
lab <- c(bio6 = "BIO6 (deg. C)", bio15 = "BIO15", soil_ph = "Soil pH", soil_moist = "Soil moisture", slope = "Slope", twi = "TWI", srad = "Summer solar radiation", forest = "Forest cover (100 m)", dist_river = "Distance to river")
for (v in keep) {
  nd <- med[rep(1, 100), , drop = FALSE]; nd[[v]] <- seq(min(dat[[v]]), max(dat[[v]]), length.out = 100)
  plot(nd[[v]], pred(mf$glm, nd, "glm"), type = "l", ylim = c(0, 1), xlab = lab[v], ylab = "P(presence)", lwd = 2)
  lines(nd[[v]], pred(mf$gam, nd, "gam"), col = 2, lwd = 2)
  lines(nd[[v]], pred(mf$rf, nd, "rf"), col = 4, lwd = 2)
}
legend("topright", c("GLM", "GAM", "RF"), col = c(1, 2, 4), lty = 1, bty = "n")
dev.off()

## importance des variables (RF)
png("out/fig_varimp_rf.png", 1000, 800, res = 200); rfp <- mf$rf; rownames(rfp$importance) <- lab[rownames(rfp$importance)]; varImpPlot(rfp, main = "Predictor importance (RF)"); dev.off()

## ---------------------------------------------------------------
## 6. PROJECTIONS : actuel, 2070-2099 RCP45 et RCP85
## ---------------------------------------------------------------
stat_r <- env_now[[names(stat_files)]]
build_env <- function(scn) {
  if (scn == "now") return(env_now[[keep]])
  cl <- intersect(keep, clim_cand)
  fut <- rast(paste0("env/", cl, "_20702099_", scn, ".tif")); names(fut) <- cl
  c(fut, stat_r)[[keep]]
}
project <- function(e) {
  out <- list()
  for (n in names(mf)) {
    f <- if (n == "rf") function(m, d) pred(m, d, "rf") else function(m, d) pred(m, d, n)
    out[[n]] <- predict(e, mf[[n]], fun = function(model, data, ...) {
      data <- as.data.frame(data); ok <- complete.cases(data)
      o <- rep(NA_real_, nrow(data)); if (any(ok)) o[ok] <- f(model, data[ok, , drop = FALSE]); o
    }, na.rm = TRUE)
  }
  out$ens <- out$glm * w["glm"] + out$gam * w["gam"] + out$rf * w["rf"]
  out
}
scen <- c("now", "RCP45", "RCP85"); P <- list()
for (s in scen) { cat("projection", s, "\n"); P[[s]] <- project(build_env(s))
  for (n in names(P[[s]])) writeRaster(P[[s]][[n]], paste0("out/proba_", n, "_", s, ".tif"), overwrite = TRUE) }

## cartes (ensemble + comparaison des algorithmes)
png("out/fig_maps_ensemble.png", 2400, 800, res = 200); par(mfrow = c(1, 3))
for (s in scen) plot(P[[s]]$ens, range = c(0, 1), main = paste("Ensemble -", c(now = "current", RCP45 = "RCP4.5", RCP85 = "RCP8.5")[s]), col = hcl.colors(50, "YlGn", rev = TRUE))
dev.off()
png("out/fig_maps_algorithms_now.png", 2400, 1600, res = 200); par(mfrow = c(2, 2))
for (n in c("glm", "gam", "rf", "ens")) plot(P$now[[n]], range = c(0, 1), main = paste(toupper(n), "- current"), col = hcl.colors(50, "YlGn", rev = TRUE))
dev.off()

## binarisation (seuil max TSS) + surface d'habitat favorable
thr <- thr_ens["thr"]; cs <- prod(res(env_now)) / 1e6   # km2 par pixel
area <- sapply(scen, function(s) global(P[[s]]$ens >= thr, "sum", na.rm = TRUE)[1, 1] * cs)
chg <- data.frame(scenario = scen, area_km2 = round(area, 1), change_pct = round(100 * (area / area["now"] - 1), 1))
print(chg); write.csv(chg, "out/habitat_area_change.csv", row.names = FALSE)

# Gain / perte / stable (ensemble, binaire)
b <- lapply(P, function(x) x$ens >= thr)
png("out/fig_change_maps.png", 1500, 900, res = 200); par(mfrow = c(1, 2))
for (s in c("RCP45", "RCP85")) {
  ch <- b[[s]] * 2 + b$now   # 0 absent, 1 perte, 2 gain, 3 stable
  plot(ch, main = paste("Change 2070-2099", sub("RCP(\\d)(\\d)", "RCP\\1.\\2", s)), col = c("grey92", "red", "blue", "darkgreen"), legend = FALSE)
  par(xpd = NA); legend(x = 2553000, y = 1172500, legend = c("never suitable", "loss", "gain", "stable"), fill = c("grey92", "red", "blue", "darkgreen"), text.col = "black", bty = "n", cex = .6, y.intersp = 1.1)
}
dev.off()


## ---------------------------------------------------------------
## 7. VALIDATION CROISÉE SPATIALE PAR BLOCS (+ indice de Boyce)
## ---------------------------------------------------------------
## Les plots voisins étant spatialement autocorrélés, la CV aléatoire peut être optimiste.
## Ici, des blocs carrés de 5 km (origine aléatoire) sont répartis aléatoirement en 5 groupes.
ex_all <- extract(env_now, pts, ID = FALSE)
xy <- sp[complete.cases(ex_all), c("x", "y")]; stopifnot(nrow(xy) == nrow(dat))
BS <- 5000; REPS <- 10; res_sp <- list()
for (r in 1:REPS) {
  ox <- runif(1, 0, BS); oy <- runif(1, 0, BS)
  blk <- paste(floor((xy$x - ox) / BS), floor((xy$y - oy) / BS)); ub <- unique(blk)
  fold <- sample(rep(1:K, length.out = length(ub)))[match(blk, ub)]
  for (k in 1:K) {
    tr <- dat[fold != k, ]; te <- dat[fold == k, ]
    if (length(unique(te$pres)) < 2) next
    m <- list(glm = fit_glm(tr), gam = fit_gam(tr), rf = fit_rf(tr))
    p <- list(glm = pred(m$glm, te, "glm"), gam = pred(m$gam, te, "gam"), rf = pred(m$rf, te, "rf"))
    ptr <- list(glm = pred(m$glm, tr, "glm"), gam = pred(m$gam, tr, "gam"), rf = pred(m$rf, tr, "rf"))
    auc_tr <- sapply(ptr, function(x) as.numeric(auc(tr$pres, x, quiet = TRUE))); wk <- auc_tr / sum(auc_tr)
    p$ens <- p$glm * wk["glm"] + p$gam * wk["gam"] + p$rf * wk["rf"]
    ptr$ens <- ptr$glm * wk["glm"] + ptr$gam * wk["gam"] + ptr$rf * wk["rf"]
    for (nm in names(p)) {
      thr_k <- best_thr(tr$pres, ptr[[nm]])["thr"]
      sens <- mean(p[[nm]][te$pres == 1] >= thr_k); spec <- mean(p[[nm]][te$pres == 0] < thr_k)
      res_sp[[length(res_sp) + 1]] <- data.frame(rep = r, fold = k, model = nm,
        AUC = as.numeric(auc(te$pres, p[[nm]], quiet = TRUE)), TSS = sens + spec - 1, sens = sens, spec = spec,
        Boyce = boyce(te$pres, p[[nm]]), Brier = mean((p[[nm]] - te$pres)^2))
    }
  }
  cat("CV spatiale, répétition", r, "/", REPS, "\n")
}
cv_sp <- do.call(rbind, res_sp)
summ_sp <- do.call(data.frame, aggregate(cbind(AUC, TSS, sens, spec, Boyce, Brier) ~ model, cv_sp, function(x) c(mean = mean(x), sd = sd(x))))
print(round(summ_sp[, -1], 3)); write.csv(summ_sp, "out/cv_spatial_performance.csv", row.names = FALSE)
cmp <- rbind(cbind(cv = "random", aggregate(cbind(AUC, TSS, Boyce, Brier) ~ model, cv, mean)),
             cbind(cv = "spatial", aggregate(cbind(AUC, TSS, Boyce, Brier) ~ model, cv_sp, mean)))
write.csv(cv, "out/cv_random_raw.csv", row.names = FALSE); write.csv(cv_sp, "out/cv_spatial_raw.csv", row.names = FALSE)
write.csv(cmp, "out/cv_random_vs_spatial.csv", row.names = FALSE); print(cmp)
cvp2 <- rbind(cbind(cv = "Random", cv[, c("model", "AUC", "TSS")]), cbind(cv = "Spatial blocks", cv_sp[, c("model", "AUC", "TSS")]))
cvp2$model <- factor(cvp2$model, levels = c("glm", "gam", "rf", "ens"), labels = c("GLM", "GAM", "RF", "Ensemble"))
png("out/fig_cv_random_vs_spatial.png", 1800, 800, res = 200); par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
pos <- c(1, 2, 4, 5, 7, 8, 10, 11)
for (mt in c("AUC", "TSS")) {
  boxplot(as.formula(paste(mt, "~ cv + model")), cvp2, at = pos, xaxt = "n", ylab = mt, main = mt, col = c("grey85", "lightblue"), xlab = "Model")
  axis(1, at = c(1.5, 4.5, 7.5, 10.5), labels = levels(cvp2$model))
  if (mt == "AUC") legend("bottomleft", c("Random CV", "Spatial block CV"), fill = c("grey85", "lightblue"), bty = "n", cex = .8)
}
dev.off()

## ---------------------------------------------------------------
## 8. IMPORTANCE DES VARIABLES PAR PERMUTATION (type biomod2 : 1 - cor)
## ---------------------------------------------------------------
set.seed(1)
fl <- list(GLM = function(d) pred(mf$glm, d, "glm"), GAM = function(d) pred(mf$gam, d, "gam"),
           RF = function(d) pred(mf$rf, d, "rf"),
           Ensemble = function(d) w["glm"] * pred(mf$glm, d, "glm") + w["gam"] * pred(mf$gam, d, "gam") + w["rf"] * pred(mf$rf, d, "rf"))
perm_imp <- function(f, d, nperm = 20) { base <- f(d)
  sapply(keep, function(v) mean(replicate(nperm, { dd <- d; dd[[v]] <- sample(dd[[v]]); 1 - cor(base, f(dd)) }))) }
imp <- sapply(fl, perm_imp, d = dat); rownames(imp) <- lab[rownames(imp)]
imp_pct <- round(100 * sweep(imp, 2, colSums(imp), "/"), 1)
print(round(imp, 3)); print(imp_pct); write.csv(round(imp, 4), "out/permutation_importance.csv")
png("out/fig_varimp_permutation.png", 1400, 900, res = 200); par(mar = c(4, 10, 2, 1))
o <- order(imp[, "Ensemble"]); barplot(t(imp[o, c("GLM", "GAM", "RF")]), beside = TRUE, horiz = TRUE, las = 1,
  col = c("black", "red", "blue"), xlab = "Permutation importance (1 - correlation)", main = "Predictor importance")
legend("bottomright", c("GLM", "GAM", "RF"), fill = c("black", "red", "blue"), bty = "n"); dev.off()

## ---------------------------------------------------------------
## 9. EXTRAPOLATION CLIMATIQUE : carte MESS (Elith et al. 2010) sur BIO6 et BIO15
## ---------------------------------------------------------------
mess1 <- function(r, ref) { Fn <- ecdf(ref); mn <- min(ref); mx <- max(ref)
  app(r, function(p) { f <- 100 * Fn(p)
    ifelse(f == 0, (p - mn) / (mx - mn) * 100, ifelse(f <= 50, 2 * f, ifelse(f < 100, 2 * (100 - f), (mx - p) / (mx - mn) * 100))) }) }
mess_res <- list(); png("out/fig_extrapolation_mess.png", 1500, 900, res = 200); par(mfrow = c(1, 2))
for (s in c("RCP45", "RCP85")) {
  e <- build_env(s); m6 <- mess1(e[["bio6"]], dat$bio6); m15 <- mess1(e[["bio15"]], dat$bio15); ms <- min(m6, m15)
  loss <- b$now & !b[[s]]
  mess_res[[s]] <- data.frame(scenario = s,
    pct_extrap_total = round(100 * global(ms < 0, "mean", na.rm = TRUE)[1, 1], 1),
    pct_extrap_bio6 = round(100 * global(m6 < 0, "mean", na.rm = TRUE)[1, 1], 1),
    pct_extrap_bio15 = round(100 * global(m15 < 0, "mean", na.rm = TRUE)[1, 1], 1),
    pct_loss_pixels_extrap = round(100 * global(mask(ms < 0, loss, maskvalues = FALSE), "sum", na.rm = TRUE)[1, 1] / global(loss, "sum", na.rm = TRUE)[1, 1], 1))
  plot(ms < 0, col = c("grey92", "orange"), legend = FALSE, main = paste("Extrapolation (MESS < 0),", sub("RCP(\\d)(\\d)", "RCP\\1.\\2", s)), cex.main = .9)
  par(xpd = NA); legend(x = 2553000, y = 1172500, legend = c("within observed range", "extrapolation"), fill = c("grey92", "orange"), text.col = "black", bty = "n", cex = .6)
}
dev.off(); mess_tab <- do.call(rbind, mess_res); print(mess_tab); write.csv(mess_tab, "out/extrapolation_mess.csv", row.names = FALSE)

cat("\nTerminé : voir le dossier out/\n")
