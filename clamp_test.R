source("clamp_part1.R")
set.seed(42)
w <- c(glm = 0.331586844474202, gam = 0.32978904959337, rf = 0.338624105932428)
mf <- list(glm = fit_glm(dat), gam = fit_gam(dat), rf = fit_rf(dat))
stat_r <- env_now[[names(stat_files)]]
build_env <- function(scn, clamp = FALSE) {
  if (scn == "now") return(env_now[[keep]])
  cl <- intersect(keep, clim_cand)
  fut <- rast(paste0("env/", cl, "_20702099_", scn, ".tif")); names(fut) <- cl
  if (clamp) for (v in cl) fut[[v]] <- clamp(fut[[v]], lower = min(dat[[v]]), upper = max(dat[[v]]), values = TRUE)
  c(fut, stat_r)[[keep]]
}
project <- function(e) {
  out <- list()
  for (n in names(mf)) {
    f <- function(m, d) pred(m, d, n)
    out[[n]] <- predict(e, mf[[n]], fun = function(model, data, ...) {
      data <- as.data.frame(data); ok <- complete.cases(data)
      o <- rep(NA_real_, nrow(data)); if (any(ok)) o[ok] <- f(model, data[ok, , drop = FALSE]); o
    }, na.rm = TRUE)
  }
  out$glm * w["glm"] + out$gam * w["gam"] + out$rf * w["rf"]
}
thr <- 0.20; cs <- prod(res(env_now)) / 1e6
E_now <- project(build_env("now"))
res_tab <- data.frame()
a0 <- global(E_now >= thr, "sum", na.rm = TRUE)[1, 1] * cs
for (s in c("RCP45", "RCP85")) for (cl in c(FALSE, TRUE)) {
  E <- project(build_env(s, cl)); a <- global(E >= thr, "sum", na.rm = TRUE)[1, 1] * cs
  res_tab <- rbind(res_tab, data.frame(scenario = s, clamped = cl, now = round(a0, 1), future = round(a, 1), change = round(100 * (a / a0 - 1), 1)))
  print(tail(res_tab, 1))
}
write.csv(res_tab, "out/clamping_test.csv", row.names = FALSE)
