## =====================================================================
## 10_v9_figures.R  -  figures of the revised (v9) manuscript
## Run from ~/HWW_NPH_project after 01_real_data.R, 05_summarise_v2.R and
## 09_summarise_revision.R (revision summaries in rev/summ, app results in rev/output)
## Usage: Rscript scripts/10_v9_figures.R <revision_folder> <figure_folder>
## =====================================================================
source("scripts/00_common.R")
a <- commandArgs(trailingOnly = TRUE)
REV <- if (length(a)) a[1] else "rev"; FIG <- if (length(a) > 1) a[2] else "figures"
dir.create(FIG, showWarnings = FALSE)
save_v9 <- function(p, file, width = 7.2, height = 4.6) ggsave(file.path(FIG, file), p, width = width, height = height, dpi = 400, bg = "white")
R <- readRDS("output/real_data_fits_v2.rds")
SHAPE_COL <- c("#D55E00", "#009E73", "#CC79A7", "#0072B2")
ext <- function(f) system.file("extdata", f, package = "hwsurv", mustWork = TRUE)

## ---------------------------------------------------------------------
## Figure 1: the transition function and three-regime trajectories
## ---------------------------------------------------------------------
# Methods: Fig1_effect_form.png
# 1. Panel a: transition function q(kappa t) = kappa t / {exp(kappa t) - 1} with kappa = 1.2564 / s, for
#    transition times s = 3, 6 and 9 months; points mark q = 0.9 and q = 0.1 (the 80% transition width).
# 2. Panel b: three-regime hazard ratios built from hazard ratios at 2, 6 and 12 months (dots), s = 6:
#    decreasing (1.5, 0.8, 0.6), increasing (0.6, 0.8, 1.2), intermediate minimum (1.4, 0.5, 1.3) and
#    intermediate maximum (0.8, 1.5, 0.8); no data are used.
z12 <- uniroot(function(u) u / expm1(u) - 0.5, c(0.1, 5))$root
qinv <- function(p) uniroot(function(u) u / expm1(u) - p, c(1e-8, 60))$root
tq <- exp(seq(log(0.1), log(40), length.out = 500))
Q <- do.call(rbind, lapply(c(3, 6, 9), function(s) data.frame(t = tq, q = hww_q(z12 / s * tq), s = paste0("s = ", s))))
Qm <- do.call(rbind, lapply(c(3, 6, 9), function(s) data.frame(t = c(qinv(0.9), qinv(0.1)) * s / z12, q = c(0.9, 0.1), s = paste0("s = ", s))))
pa <- ggplot(Q, aes(t, q, colour = s)) + geom_line(linewidth = 0.7) + geom_point(data = Qm, size = 1.6) +
  geom_hline(yintercept = c(0.1, 0.5, 0.9), colour = "grey80", linewidth = 0.25) +
  scale_x_log10(breaks = c(0.1, 0.3, 1, 3, 6, 12, 30), labels = c("0.1", "0.3", "1", "3", "6", "12", "30")) +
  scale_colour_manual(values = c("#E69F00", "#009E73", "#0072B2")) +
  labs(x = "Months (log scale)", y = expression(q(kappa * t)), tag = "a", title = "Transition function") +
  theme_paper() + theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1))
t2 <- exp(seq(log(0.3), log(18), length.out = 400))
shp <- list("Decreasing" = c(1.5, 0.8, 0.6), "Increasing" = c(0.6, 0.8, 1.2),
            "Intermediate minimum" = c(1.4, 0.5, 1.3), "Intermediate maximum" = c(0.8, 1.5, 0.8))
E <- do.call(rbind, lapply(names(shp), function(n) data.frame(t = t2, hr = exp(eta_anchor3(shp[[n]], THETA_TIMES, 6)(t2)), form = n)))
E$form <- factor(E$form, names(shp))
A <- do.call(rbind, lapply(names(shp), function(n) data.frame(t = THETA_TIMES, hr = shp[[n]], form = n)))
A$form <- factor(A$form, names(shp))
pb <- ggplot(E, aes(t, hr, colour = form)) + geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) +
  geom_line(linewidth = 0.7) + geom_point(data = A, size = 1.6) + scale_colour_manual(values = SHAPE_COL) +
  scale_y_log10(breaks = c(0.4, 0.6, 1, 1.5, 2.5)) + coord_cartesian(ylim = c(0.3, 3.2)) +
  scale_x_continuous(breaks = c(0, 2, 6, 12, 18)) +
  labs(x = "Months", y = "Hazard ratio", tag = "b", title = "Illustrative three-regime trajectories") +
  theme_paper() + theme(legend.position = "bottom") + guides(colour = guide_legend(ncol = 2))
save_v9(pa + pb, "Fig1_effect_form.png", height = 3.6)

## ---------------------------------------------------------------------
## Figure 2: simultaneous coverage of the anchor hazard ratios
## ---------------------------------------------------------------------
# Methods: Fig2_coverage.png
# 1. Simultaneous coverage of the three anchor log hazard ratios (2, 6, 12 months; max-|Z| intervals for model-based
#    methods, the YPmodel simultaneous band for Yang-Prentice), scenarios S1-S6 and N0-N5, n = 300 and 600.
# 2. HWW-3R, piecewise Cox, Cox natural-spline and RP-spline: 1000 replicates (original study);
#    HWW-3R averaged over the transition time, quadratic in log t and Yang-Prentice: 500 replicates (revision runs).
# 3. Grey band: 0.95 +/- 2 Monte Carlo SE for 500 replicates (0.931 to 0.969); values below 0.5 drawn at 0.5.
old <- read.csv("output/P_rates.csv")
old <- old[old$exp == "III" & old$quantity == "cover_simultaneous" &
           old$method %in% c("HWW-M2", "Cox-PW", "Cox-spline", "RP-spline-tvc"), c("scen", "n", "method", "rate")]
old$method <- c("HWW-M2" = "HWW-3R", "Cox-PW" = "Cox piecewise", "Cox-spline" = "Cox spline", "RP-spline-tvc" = "RP-spline")[old$method]
new <- read.csv(file.path(REV, "summ/indicators.csv"))
new <- new[new$exp == "A" & new$quantity == "cover_simultaneous" & new$method %in% c("HWW-3R MA", "QuadLog", "YP"), ]
new <- data.frame(scen = new$scen, n = new$n, method = c("HWW-3R MA" = "HWW-3R, averaged over s", QuadLog = "Quadratic in log t",
                  YP = "Yang-Prentice")[new$method], rate = new$mean)
C <- rbind(old, new)
lev <- c("HWW-3R", "HWW-3R, averaged over s", "Quadratic in log t", "RP-spline", "Cox spline", "Cox piecewise", "Yang-Prentice")
C$method <- factor(C$method, lev)
C$scen <- factor(C$scen, rev(c("S1", "N0", "S2", "S3", "S4", "S5", "S6", "N1", "N2", "N3", "N4", "N5")))
C$n <- factor(paste0("n = ", C$n), c("n = 300", "n = 600"))
C$plot <- pmax(C$rate, 0.5)
f2 <- ggplot(C, aes(plot, scen, colour = method, shape = method)) +
  annotate("rect", xmin = 0.931, xmax = 0.969, ymin = -Inf, ymax = Inf, fill = "grey88") +
  geom_vline(xintercept = 0.95, colour = "grey45", linewidth = 0.3) +
  geom_point(size = 1.7, position = position_dodge(width = 0.65)) + facet_wrap(~n) +
  scale_colour_manual(values = c("#009E73", "#56B4E9", "#E69F00", "#CC79A7", "#000000", "#999999", "#D55E00")) +
  scale_shape_manual(values = c(16, 1, 17, 15, 3, 4, 18)) +
  scale_x_continuous(limits = c(0.5, 1), breaks = c(0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1)) +
  labs(x = "Simultaneous coverage of the three anchor hazard ratios", y = NULL) +
  theme_paper() + theme(legend.position = "bottom", panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25)) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
save_v9(f2, "Fig2_coverage.png", height = 5.0)

## ---------------------------------------------------------------------
## Figures 3 and S-figure: applications (survival fits and hazard ratio)
## ---------------------------------------------------------------------
# Methods: Fig3_applications.png, FigS_applications_other.png
# 1. Top row: Kaplan-Meier curves (thin steps) and survival from the primary model (HWW baseline, three-regime
#    effect, s = 6 months), by arm.
# 2. Bottom row: estimated hazard ratio (line), 95% Scheffe simultaneous band (shaded), 95% pointwise interval
#    (dashed); piecewise Cox estimate on (0,3], (3,9] and after 9 months (grey steps, pointwise 95% CI as thin bars).
# 3. Strip under each hazard-ratio panel: zero-location set for possible crossings in [1, tau] (Scheffe band).
app_panels <- function(idx, tag0 = 0) {
  top <- list(); bot <- list()
  for (j in seq_along(idx)) {
    i <- idx[j]; tr <- R$trials[i, ]; d <- read.csv(ext(paste0(tr$key, ".csv"))); m2 <- R$fits[[tr$key]]$M2
    tg <- seq(0.01, max(d$time), length.out = 300); S <- hww_surv(m2, tg)
    km <- survfit(Surv(time, status) ~ z, d)
    K <- data.frame(time = km$time, surv = km$surv, arm = rep(c(tr$ctl, tr$trt), km$strata))
    M <- rbind(data.frame(time = tg, surv = S[, "S0"], arm = tr$ctl), data.frame(time = tg, surv = S[, "S1"], arm = tr$trt))
    K$arm <- factor(K$arm, c(tr$ctl, tr$trt)); M$arm <- factor(M$arm, c(tr$ctl, tr$trt))
    top[[j]] <- ggplot() + geom_step(data = K, aes(time, surv, colour = arm), linewidth = 0.35) +
      geom_line(data = M, aes(time, surv, colour = arm), linewidth = 0.9, alpha = 0.85) +
      scale_colour_manual(values = unname(PAL[c("control", "treated")])) + scale_y_continuous(limits = c(0, 1)) +
      labs(x = "Months", y = "Survival", title = tr$label, tag = letters[tag0 + j]) +
      theme_paper() + theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1))
    tg2 <- exp(seq(log(0.5), log(min(max(d$time), 24)), length.out = 300))
    bs <- hww_band(m2, tg2); bp <- hww_band(m2, tg2, type = "pointwise")
    cp <- cox_pw(d); cp$to <- pmin(cp$to, max(tg2)); cp$mid <- sqrt(pmax(cp$from, 0.5) * cp$to)
    cs <- hww_crossing_set(m2, window = c(CROSS_LOWER, tr$tau)); yl <- c(0.2, 4)
    g <- ggplot() + geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) +
      geom_ribbon(data = bs, aes(time, ymin = pmax(exp(lower), yl[1]), ymax = pmin(exp(upper), yl[2])), fill = "#009E73", alpha = 0.22) +
      geom_line(data = bp, aes(time, exp(lower)), linetype = "dashed", colour = "#009E73", linewidth = 0.35) +
      geom_line(data = bp, aes(time, exp(upper)), linetype = "dashed", colour = "#009E73", linewidth = 0.35) +
      geom_segment(data = cp, aes(x = pmax(from, 0.5), xend = to, y = exp(log_hr), yend = exp(log_hr)), colour = "grey55", linewidth = 0.5) +
      geom_errorbar(data = cp, aes(x = mid, ymin = pmax(exp(log_hr - 1.96 * se), yl[1]), ymax = pmin(exp(log_hr + 1.96 * se), yl[2])),
                    colour = "grey55", width = 0, linewidth = 0.3) +
      geom_line(data = bs, aes(time, exp(log_hr)), colour = "#009E73", linewidth = 0.9) +
      scale_y_log10(limits = yl, breaks = c(0.25, 0.5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4")) +
      scale_x_continuous(limits = c(0, max(tg2))) +
      labs(x = NULL, y = "Hazard ratio", title = tr$label, tag = letters[tag0 + length(idx) + j]) + theme_paper() +
      theme(axis.text.x = element_blank())
    strip <- ggplot() + annotate("rect", xmin = CROSS_LOWER, xmax = tr$tau, ymin = 0, ymax = 1, fill = "grey95") +
      { if (nrow(cs$intervals)) geom_rect(data = cs$intervals, aes(xmin = start, xmax = end, ymin = 0, ymax = 1), fill = "#D55E00") } +
      scale_x_continuous(limits = c(0, max(tg2))) + scale_y_continuous(breaks = 0.5, labels = "Zero set") +
      labs(x = "Months", y = NULL) + theme_paper() + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())
    bot[[j]] <- g / strip + plot_layout(heights = c(5, 0.6))
  }
  list(top = top, bot = bot)
}
cap <- paste("Top: Kaplan-Meier (thin steps) and primary model (thick lines). Bottom: estimated hazard ratio (green line), 95% Scheffe",
             "simultaneous band (shaded), 95% pointwise interval (dashed), piecewise Cox estimate with pointwise 95% CI (grey);",
             "orange strip: zero-location set for possible crossings in [1, tau] (grey: window).", sep = "\n")
P <- app_panels(c(2, 1))
f3 <- (P$top[[1]] | P$top[[2]]) / (P$bot[[1]] | P$bot[[2]]) + plot_layout(heights = c(1, 1.25))
save_v9(f3, "Fig3_applications.png", height = 6.4)
P2 <- app_panels(c(3, 4, 5))
fs <- (P2$top[[1]] | P2$top[[2]] | P2$top[[3]]) / (P2$bot[[1]] | P2$bot[[2]] | P2$bot[[3]]) + plot_layout(heights = c(1, 1.25))
save_v9(fs, "FigS_applications_other.png", height = 6.0)

## ---------------------------------------------------------------------
## Supplementary figure: locations of point-estimate crossings under no difference
## ---------------------------------------------------------------------
# Methods: FigS_null_crossings.png
# 1. Scenario N0 (hazard ratio 1), HWW-3R with s = 6, 1000 replicates per sample size (original study).
# 2. First estimated root of the fitted log hazard ratio in [1, 18] months, among replicates with a root.
nc <- read.csv(file.path(REV, "null_crossings.csv"))
nc$n <- factor(paste0("n = ", nc$n), c("n = 300", "n = 600"))
fn <- ggplot(nc[is.finite(nc$value), ], aes(value)) +
  geom_histogram(breaks = exp(seq(log(1), log(18), length.out = 25)), fill = "#009E73", colour = "white", linewidth = 0.2) +
  facet_wrap(~n) + scale_x_log10(breaks = c(1, 2, 3, 6, 12, 18)) +
  labs(x = "Estimated first crossing (months, log scale)", y = "Replicates") + theme_paper()
save_v9(fn, "FigS_null_crossings.png", height = 2.6)
cat("v9 figures done\n")
