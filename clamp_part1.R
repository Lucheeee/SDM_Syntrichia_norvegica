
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
