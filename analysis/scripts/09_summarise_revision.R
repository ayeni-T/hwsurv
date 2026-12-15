## =====================================================================
## 09_summarise_revision.R  -  summaries of the revision simulations (07_revision_sims.R)
## Run from the folder that holds sim_rev_out/. Writes summ/*.csv
## =====================================================================
suppressPackageStartupMessages(library(hwsurv))
dir.create("summ", showWarnings = FALSE)
tt <- readRDS("sim_rev_out/truth.rds"); cells <- tt$cells
f <- sprintf("sim_rev_out/task_%04d.rds", 1:1521)
L <- lapply(f, readRDS); isE <- vapply(L, function(x) !"method" %in% names(x), TRUE)
E <- do.call(rbind, L[isE]); X <- do.call(rbind, L[!isE]); X$cell <- as.integer(X$cell)
saveRDS(X, "summ/all.rds")
key <- c("exp", "cell", "scen", "n", "label", "method")
tr_of <- function(c) tt$truth[[c]]

## ---- anchors: coverage, bias, empirical vs model SE ------------------------------
A <- X[X$quantity %in% c("theta2", "theta6", "theta12"), ]
A$k <- match(A$quantity, c("theta2", "theta6", "theta12"))
A$truth <- mapply(function(c, k) tr_of(c)$log_hr[k], A$cell, A$k)
A <- A[is.finite(A$value) & is.finite(A$se) & A$se > 0, ]
anc <- do.call(rbind, lapply(split(A, A[, c(key, "k")], drop = TRUE), function(d) data.frame(
  d[1, key], k = d$k[1], R = nrow(d), truth = d$truth[1], bias = mean(d$value - d$truth),
  emp_se = sd(d$value), mean_se = mean(d$se), cover = mean(abs(d$value - d$truth) <= 1.96 * d$se),
  rmse = sqrt(mean((d$value - d$truth)^2)))))
write.csv(anc, "summ/anchors.csv", row.names = FALSE)

## ---- scalar indicators: mean by cell x method ---------------------------------------
num_q <- c("finite", "cover_marginal", "cover_simultaneous", "usable", "posdef", "w_tM6", "B_ok", "tM",
           "n_roots", grep("^cset_(cover|frac|supp)_|^crit_", unique(X$quantity), value = TRUE))
S <- X[X$quantity %in% num_q, ]
sc <- aggregate(value ~ exp + cell + scen + n + label + method + quantity, S,
                function(v) c(mean = mean(v, na.rm = TRUE), cnt = sum(!is.na(v))), na.action = na.pass)
sc <- data.frame(sc[, 1:7], mean = sc$value[, "mean"], cnt = sc$value[, "cnt"])
write.csv(sc, "summ/indicators.csv", row.names = FALSE)

## ---- tests: rejection rate of constancy at 5% ---------------------------------------
P <- X[X$quantity == "p_const" & is.finite(X$value), ]
pc <- aggregate(value ~ exp + cell + scen + n + label + method, P, function(v) c(rej = mean(v < 0.05), R = length(v)))
pc <- data.frame(pc[, 1:6], reject = pc$value[, "rej"], R = pc$value[, "R"])
write.csv(pc, "summ/pconst.csv", row.names = FALSE)

## ---- ordering rules ---------------------------------------------------------------------
C <- X[grepl("^pattern_", X$quantity), ]
C$true <- vapply(C$cell, function(c) { p <- tr_of(c)$pattern; if (is.null(p)) NA_character_ else p }, "")
cl <- do.call(rbind, lapply(split(C, C[, c(key, "quantity")], drop = TRUE), function(d) {
  def <- d$txt != "inconclusive"
  data.frame(d[1, key], rule = sub("pattern_", "", d$quantity[1]), true = d$true[1], R = nrow(d),
             definitive = sum(def), correct = sum(def & d$txt == d$true), incorrect = sum(def & d$txt != d$true))
}))
write.csv(cl, "summ/ordering.csv", row.names = FALSE)

## ---- first-root delta interval (conditional / unconditional) ----------------------------
Rt <- X[X$quantity == "crossing", ]
Rt$true1 <- vapply(Rt$cell, function(c) { z <- tr_of(c)$crossing; if (is.null(z) || !length(z)) NA_real_ else z[1] }, 0)
rt <- do.call(rbind, lapply(split(Rt, Rt[, key], drop = TRUE), function(d) {
  R <- length(unique(X$rep[X$cell == d$cell[1] & X$method == d$method[1] & X$quantity == "finite"]))
  ok <- is.finite(d$value) & is.finite(d$se)
  cv <- ok & abs(d$value - d$true1) <= 1.96 * d$se
  data.frame(d[1, key], R = R, true1 = d$true1[1], found = sum(ok), cover_cond = mean(cv[ok]), cover_uncond = sum(cv) / R)
}))
write.csv(rt, "summ/first_root.csv", row.names = FALSE)

## ---- experiment E: events-scaled contrast variances --------------------------------------
write.csv(E, "summ/expE_raw.csv", row.names = FALSE)
cat("done\n")
