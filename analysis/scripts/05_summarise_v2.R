## =====================================================================
## 05_summarise_v2.R  -  performance measures for the revised simulation
## Usage:  Rscript scripts/05_summarise_v2.R          (all task files)
##         Rscript scripts/05_summarise_v2.R pilot    (pilot file only)
## Writes output/P_*.csv. Coverage of the crossing time is reported both
## conditional on a crossing being found and unconditionally (a replicate
## with no estimated crossing counts as a miss).
## =====================================================================
args <- commandArgs(trailingOnly = TRUE)
pilot <- length(args) && args[1] == "pilot"
dir.create("output", showWarnings = FALSE)
TR <- readRDS("sim_v2_out/truth.rds")
files <- if (pilot) "sim_v2_out/task_pilot.rds" else list.files("sim_v2_out", "^task_[0-9]+\\.rds$", full.names = TRUE)
cat("reading", length(files), "files\n")
res <- do.call(rbind, lapply(files, readRDS))
res$key <- paste(res$cell, res$method, sep = "|")
cells <- TR$cells
tag <- if (pilot) "_pilot" else ""
wr <- function(x, f) write.csv(x, file.path("output", paste0(f, tag, ".csv")), row.names = FALSE)
mcse <- function(p, R) sqrt(p * (1 - p) / R)

## ---- estimand performance (bias, SEs, RMSE, coverage, width) ------------------
perf <- function(est, se, truth) {
  ok <- is.finite(est) & is.finite(se); e <- est[ok]; s <- se[ok]; R <- length(e)
  if (!R || !is.finite(truth)) return(NULL)
  cov <- mean(abs(e - truth) <= 1.96 * s)
  data.frame(R = R, bias = mean(e) - truth, median_bias = stats::median(e) - truth, empSE = stats::sd(e),
             modSE = mean(s), se_ratio = mean(s) / stats::sd(e), rmse = sqrt(mean((e - truth)^2)),
             coverage = cov, mcse_cov = mcse(cov, R), width = mean(2 * 1.96 * s))
}
truth_value <- function(cell, q) {
  tr <- TR$truth[[cell]]
  if (cells$exp[cell] == "I")
    return(switch(q, log_lambda = log(tr$lambda), a = tr$a, b = tr$b, S12 = tr$S12, rmst18 = tr$rmst18,
                  log_turning = if (is.finite(tr$turning)) log(tr$turning) else NA, NA))
  if (grepl("^theta", q)) return(tr$log_hr[match(sub("theta", "", q), c("2", "6", "12"))])
  if (grepl("^sdiff", q)) return(tr$surv_diff[match(sub("sdiff", "", q), c("2", "6", "12"))])
  switch(q, rmst_diff = tr$rmst_diff, rmst_0_3 = tr$rmst_intervals[1], rmst_3_9 = tr$rmst_intervals[2],
         rmst_9_18 = tr$rmst_intervals[3], crossing = tr$crossing, NA)
}
EST_Q <- c("log_lambda", "a", "b", "S12", "rmst18", "log_turning", "theta2", "theta6", "theta12",
           "rmst_diff", "rmst_0_3", "rmst_3_9", "rmst_9_18", "sdiff2", "sdiff6", "sdiff12")
E <- res[res$quantity %in% EST_Q, ]
P_est <- do.call(rbind, lapply(split(E, list(E$cell, E$method, E$quantity), drop = TRUE), function(x) {
  p <- perf(x$value, x$se, truth_value(x$cell[1], x$quantity[1]))
  if (is.null(p)) return(NULL)
  cbind(exp = x$exp[1], cell = x$cell[1], scen = x$scen[1], n = x$n[1], label = x$label[1],
        method = x$method[1], quantity = x$quantity[1], truth = truth_value(x$cell[1], x$quantity[1]), p)
}))
wr(P_est, "P_estimands")

## ---- rates (joint coverage, tests, usable fits, crossing sets) -------------------
RATE_Q <- c("cover_all_marginal", "cover_simultaneous", "cover_region", "p_const", "p_K", "p_K_LR",
            "usable", "posdef", "cset_covers_zeros", "cset_supported", "cset_loglength", "b_near_minus1", "n_roots")
Rr <- res[res$quantity %in% RATE_Q, ]
P_rate <- do.call(rbind, lapply(split(Rr, list(Rr$cell, Rr$method, Rr$quantity), drop = TRUE), function(x) {
  v <- x$value[is.finite(x$value)]; q <- x$quantity[1]
  val <- if (q %in% c("p_const", "p_K", "p_K_LR")) mean(v < 0.05) else mean(v)
  data.frame(exp = x$exp[1], cell = x$cell[1], scen = x$scen[1], n = x$n[1], label = x$label[1],
             method = x$method[1], quantity = if (grepl("^p_", q)) paste0("reject_", q) else q,
             R = length(v), rate = val, mcse = if (q %in% c("cset_loglength", "n_roots")) NA else mcse(val, length(v)))
}))
wr(P_rate, "P_rates")

## ---- pattern classification -------------------------------------------------------
Cl <- res[res$quantity %in% c("pattern_ellipse", "pattern_box", "shape_ci"), ]
P_class <- do.call(rbind, lapply(split(Cl, list(Cl$cell, Cl$method, Cl$quantity), drop = TRUE), function(x) {
  cell <- x$cell[1]; tr <- TR$truth[[cell]]
  truth <- if (cells$exp[cell] == "I") tr$shape else tr$pattern
  if (identical(truth, "constant")) truth <- "boundary"
  p <- x$txt; R <- length(p); def <- !is.na(p) & p != "inconclusive"
  data.frame(exp = x$exp[1], cell = cell, scen = x$scen[1], n = x$n[1], label = x$label[1],
             method = x$method[1], rule = x$quantity[1], true_pattern = truth, R = R,
             correct = mean(def & p == truth), wrong = mean(def & p != truth),
             inconclusive = mean(!def), mcse_wrong = mcse(mean(def & p != truth), R))
}))
wr(P_class, "P_classification")

## ---- crossing time: found, conditional and unconditional coverage -------------------
Cr <- res[res$quantity == "crossing", ]
P_cross <- do.call(rbind, lapply(split(Cr, list(Cr$cell, Cr$method), drop = TRUE), function(x) {
  cell <- x$cell[1]; truth <- TR$truth[[cell]]$crossing
  R_all <- length(unique(res$rep[res$cell == cell]))
  found <- is.finite(x$value) & is.finite(x$se)
  e <- x$value[found]; s <- x$se[found]
  if (!is.finite(truth))
    return(data.frame(exp = x$exp[1], cell = cell, scen = x$scen[1], n = x$n[1], label = x$label[1],
                      method = x$method[1], truth = NA, R = R_all, found = sum(found) / R_all,
                      bias = NA, cond_coverage = NA, uncond_coverage = NA))
  cov <- abs(e - truth) <= 1.96 * s
  data.frame(exp = x$exp[1], cell = cell, scen = x$scen[1], n = x$n[1], label = x$label[1],
             method = x$method[1], truth = truth, R = R_all, found = sum(found) / R_all,
             bias = mean(e) - truth, cond_coverage = mean(cov), uncond_coverage = sum(cov) / R_all)
}))
wr(P_cross, "P_crossing")

## ---- AIC choice among the fitted forms or baselines ------------------------------------
A <- res[res$quantity == "AIC" & is.finite(res$value), ]
A <- A[A$method %in% c("HWW-M0", "HWW-M1", "HWW-2R", "HWW-M2", "HWW-M3") | A$exp == "II", ]
best <- do.call(rbind, lapply(split(A, list(A$cell, A$rep), drop = TRUE), function(x) x[which.min(x$value), ]))
P_aic <- as.data.frame(prop.table(table(paste(best$exp, best$cell, best$scen, best$n), best$method), 1))
names(P_aic) <- c("cell", "method", "share_lowest_AIC")
wr(P_aic, "P_aic_choice")

## ---- events -------------------------------------------------------------------------------
ev <- unique(res[, c("cell", "rep", "events", "events_late")])
wr(aggregate(cbind(events, events_late) ~ cell, ev, mean), "P_events")
cat("summaries written\n")
