## 11_export_rev_apps.R - flatten output/rev_app_<k>.rds (08_revision_apps.R) into CSV files
a <- commandArgs(trailingOnly = TRUE); IN <- if (length(a)) a[1] else "output"; OUT <- if (length(a) > 1) a[2] else "appcsv"
dir.create(OUT, showWarnings = FALSE)
L <- lapply(1:5, function(k) readRDS(file.path(IN, sprintf("rev_app_%d.rds", k))))
tag <- function(r, df) cbind(trial = r$trial, df)
anc <- function(r, x, what) if (!is.null(x)) tag(r, cbind(what = what, x$table, ellipse = x$patterns[["ellipse"]], box = x$patterns[["box"]], holm = x$patterns[["holm"]]))
W <- function(df, f) write.csv(df, file.path(OUT, f), row.names = FALSE)
W(do.call(rbind, lapply(L, function(r) rbind(anc(r, r$primary, "primary (2,6,12)"), anc(r, r$anchors_alt$a1_4_12, "anchors (1,4,12)"),
                                               anc(r, r$anchors_alt$a3_6_18, "anchors (3,6,18)")))), "anchors.csv")
W(do.call(rbind, lapply(L, function(r) tag(r, r$csets))), "csets.csv")
W(do.call(rbind, lapply(L, function(r) { b <- r$boot; m <- r$ma
  rbind(data.frame(trial = r$trial, what = "bootstrap over s", time = c(2, 6, 12), hr = exp(b$estimate), lower = exp(b$percentile[, 1]),
                   upper = exp(b$percentile[, 2]), sim_lower = exp(b$simultaneous[, 1]), sim_upper = exp(b$simultaneous[, 2]),
                   s = b$tM, ellipse = b$patterns[["ellipse"]], box = b$patterns[["box"]], holm = b$patterns[["holm"]],
                   sel = paste(names(b$selected), as.integer(b$selected), sep = ":", collapse = " ")),
        data.frame(trial = r$trial, what = "averaged over s", time = c(2, 6, 12), hr = m$table$hr, lower = m$table$lower, upper = m$table$upper,
                   sim_lower = m$simultaneous$lower, sim_upper = m$simultaneous$upper, s = NA,
                   ellipse = m$patterns[["ellipse"]], box = m$patterns[["box"]], holm = m$patterns[["holm"]],
                   sel = paste(names(m$weights), sprintf("%.2f", m$weights), sep = ":", collapse = " "))) })), "tm.csv")
W(do.call(rbind, lapply(L, function(r) { ba <- r$baseline_avg
  data.frame(trial = r$trial, time = c(2, 6, 12), hr = ba$table$hr, lower = ba$table$lower, upper = ba$table$upper,
             sim_lower = ba$simultaneous$lower, sim_upper = ba$simultaneous$upper,
             ellipse = ba$patterns[["ellipse"]], box = ba$patterns[["box"]], holm = ba$patterns[["holm"]]) })), "baseline_avg.csv")
W(do.call(rbind, lapply(L, function(r) tag(r, r$baseline_avg$per_baseline))), "baseline_each.csv")
W(do.call(rbind, lapply(L, function(r) data.frame(trial = r$trial, profile_best = r$profile$tM[which.max(r$profile$logLik)],
  rho = r$rho$rho, rho_lo = r$rho$lower, rho_hi = r$rho$upper, rho_p = r$rho$LR_p,
  quad_hr2 = r$quadlog$table$hr[1], quad_hr6 = r$quadlog$table$hr[2], quad_hr12 = r$quadlog$table$hr[3],
  quad_AIC = r$quadlog$AIC, AIC_3R = r$quadlog$AIC_3R, quad_pattern = r$quadlog$patterns[["ellipse"]],
  quad_supp = r$quadlog$csets$supported[r$quadlog$csets$type == "scheffe" & r$quadlog$csets$lower == 1],
  yp_hr2 = r$yp$anchors$hr[1], yp_hr6 = r$yp$anchors$hr[2], yp_hr12 = r$yp$anchors$hr[3], yp_supp = r$yp$supported,
  jit_lo = quantile(r$jitter$hr2, .025), jit_hi = quantile(r$jitter$hr2, .975), jit_supp = mean(r$jitter$supported),
  C_EM = r$design$C[1], C_ML = r$design$C[2], eV11 = r$design$eV[1, 1], eV12 = r$design$eV[1, 2], eV22 = r$design$eV[2, 2],
  events = r$events, n = r$n))), "other.csv")
W(do.call(rbind, lapply(L, function(r) data.frame(trial = r$trial, tM = r$profile$tM, logLik = r$profile$logLik))), "profile.csv")
cat("exported\n")
