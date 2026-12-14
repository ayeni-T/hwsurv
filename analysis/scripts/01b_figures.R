## =====================================================================
## 01b_figures.R  -  Figures 1-4 of the revised paper
## Needs output/real_data_fits_v2.rds from 01_real_data.R
## =====================================================================
source("scripts/00_common.R")
R <- readRDS("output/real_data_fits_v2.rds")
SHAPE_COL <- c("#D55E00", "#009E73", "#CC79A7", "#0072B2")

## ---------------------------------------------------------------------
## Figure 1: the HWW distribution, one (a, b) pair per shape, lambda = 0.5
## ---------------------------------------------------------------------
# Methods: Fig1_distribution.png
# 1. HWW distribution with lambda = 0.5 and one (a, b) pair in each region of the shape theorem:
#    increasing (a = 1, b = 0.8), decreasing (a = -0.4, b = -0.5), bathtub (a = -0.5, b = 0.6),
#    unimodal (a = 1.2, b = -0.6).
# 2. Hazard, density, survival and cumulative distribution functions from hhww, dhww, shww and phww
#    (cumulative hazard by numerical integration); no data are used.
pars <- data.frame(shape = c("Increasing (a = 1, b = 0.8)", "Decreasing (a = -0.4, b = -0.5)",
                             "Bathtub (a = -0.5, b = 0.6)", "Unimodal (a = 1.2, b = -0.6)"),
                   a = c(1, -0.4, -0.5, 1.2), b = c(0.8, -0.5, 0.6, -0.6))
tt <- seq(0.02, 8, length.out = 300)
D <- do.call(rbind, lapply(seq_len(nrow(pars)), function(i) {
  a <- pars$a[i]; b <- pars$b[i]
  rbind(data.frame(t = tt, y = hhww(tt, 0.5, a, b), fn = "Hazard", shape = pars$shape[i]),
        data.frame(t = tt, y = dhww(tt, 0.5, a, b), fn = "Density", shape = pars$shape[i]),
        data.frame(t = tt, y = shww(tt, 0.5, a, b), fn = "Survival", shape = pars$shape[i]),
        data.frame(t = tt, y = phww(tt, 0.5, a, b), fn = "Distribution function", shape = pars$shape[i]))
}))
D$shape <- factor(D$shape, pars$shape)
panel1 <- function(f, ttl, ylim = NULL, tag = NULL) {
  ggplot(D[D$fn == f, ], aes(t, y, colour = shape)) + geom_line(linewidth = 0.7) +
    scale_colour_manual(values = SHAPE_COL) +
    coord_cartesian(ylim = ylim) + labs(x = "Time", y = f, title = ttl, tag = tag) + theme_paper()
}
f1 <- (panel1("Hazard", "Hazard function", c(0, 1.6), "a") +
       panel1("Density", "Density", c(0, 0.6), "b") +
       panel1("Survival", "Survival function", c(0, 1), "c") +
       panel1("Distribution function", "Distribution function", c(0, 1), "d")) +
  plot_layout(ncol = 2, guides = "collect") & theme(legend.position = "bottom") &
  guides(colour = guide_legend(ncol = 2))
save_fig(f1, "Fig1_distribution.png", height = 5.6)

## ---------------------------------------------------------------------
## Figure 2: treatment-effect forms
## ---------------------------------------------------------------------
# Methods: Fig2_effect_forms.png
# 1. Panel a: three-regime log hazard ratio eta(t) = beta0 + D q + 4K q(1 - q), q = q(kappa t), t_M = 6,
#    built from hazard ratios at 2, 6 and 12 months: decreasing (1.5, 0.8, 0.6), increasing (0.6, 0.8, 1.2),
#    intermediate minimum (1.4, 0.5, 1.3, two crossings) and intermediate maximum (0.8, 1.5, 0.8).
# 2. Panel b: proportional (HWW-PH), piecewise (HWW-PW, cuts 3 and 9 months), two-regime (HWW-2R), three-regime (HWW-3R)
#    and logistic-switch (HWW-LS) forms at illustrative values; no data are used.
t2 <- exp(seq(log(0.3), log(18), length.out = 400))
shp <- list("Decreasing" = c(1.5, 0.8, 0.6), "Increasing" = c(0.6, 0.8, 1.2),
            "Intermediate minimum" = c(1.4, 0.5, 1.3), "Intermediate maximum" = c(0.8, 1.5, 0.8))
E <- do.call(rbind, lapply(names(shp), function(n)
  data.frame(t = t2, hr = exp(eta_anchor3(shp[[n]], THETA_TIMES, 6)(t2)), form = n)))
E$form <- factor(E$form, names(shp))
A <- do.call(rbind, lapply(names(shp), function(n) data.frame(t = THETA_TIMES, hr = shp[[n]], form = n)))
A$form <- factor(A$form, names(shp))
pa <- ggplot(E, aes(t, hr, colour = form)) + geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) +
  geom_line(linewidth = 0.7) + geom_point(data = A, size = 1.6) +
  scale_colour_manual(values = SHAPE_COL) +
  scale_y_log10(breaks = c(0.4, 0.6, 1, 1.5, 2.5)) + coord_cartesian(ylim = c(0.3, 3.2)) + scale_x_continuous(breaks = c(0, 2, 6, 12, 18)) +
  labs(x = "Months", y = "Hazard ratio", tag = "a",
       title = "Three-regime hazard-ratio trajectories") +
  theme_paper() + theme(legend.position = "bottom") + guides(colour = guide_legend(ncol = 2))
sp2r <- hwsurv:::.effect_spec("tworegime", tM = 6); sp2 <- hwsurv:::.effect_spec("smooth", tM = 6)
sp3 <- hwsurv:::.effect_spec("logistic")
F <- rbind(
  data.frame(t = t2, hr = 0.75, model = "HWW-PH (proportional)"),
  data.frame(t = t2, hr = exp(c(log(1.4), log(0.75), log(0.6))[findInterval(t2, PW_CUTS) + 1]), model = "HWW-PW (piecewise)"),
  data.frame(t = t2, hr = exp(sp2r$eta(t2, c(log(0.6), 0.8))), model = "HWW-2R (two-regime)"),
  data.frame(t = t2, hr = exp(eta_anchor3(c(1.3, 0.55, 0.8), THETA_TIMES, 6)(t2)), model = "HWW-3R (three-regime)"),
  data.frame(t = t2, hr = exp(sp3$eta(t2, c(log(1.5), log(0.6), log(3), qlogis(4 / 20)))), model = "HWW-LS (logistic switch)"))
F$model <- factor(F$model, unique(F$model))
pb <- ggplot(F, aes(t, hr, colour = model)) + geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = c("#999999", "#E69F00", "#56B4E9", "#009E73", "#0072B2")) +
  scale_y_log10(breaks = c(0.4, 0.6, 1, 1.5, 2.5)) + coord_cartesian(ylim = c(0.3, 3.2)) + scale_x_continuous(breaks = c(0, 3, 9, 12, 18)) +
  labs(x = "Months", y = "Hazard ratio", tag = "b", title = "Comparison of treatment-effect specifications") +
  theme_paper() + theme(legend.position = "bottom") + guides(colour = guide_legend(ncol = 2))
save_fig(pa + pb, "Fig2_effect_forms.png", height = 3.9)

## ---------------------------------------------------------------------
## Figure 3: survival fits of the primary model and Rotterdam extrapolation
## ---------------------------------------------------------------------
# Methods: Fig3_survival_fits.png
# 1. Panels a-e: Kaplan-Meier curves of the reconstructed trial data (thin steps) and survival from the
#    primary model, HWW three-regime (HWW-3R) with t_M = 6 months fixed (thick lines), by arm.
# 2. Panel f: Rotterdam cohort; HWW and Weibull baselines fitted to follow-up censored at 5 years and
#    extrapolated to 15 years, against the Kaplan-Meier curve from full follow-up (no covariates).
ext <- function(f) system.file("extdata", f, package = "hwsurv", mustWork = TRUE)
pl <- list()
for (i in seq_len(nrow(R$trials))) {
  tr <- R$trials[i, ]; d <- read.csv(ext(paste0(tr$key, ".csv"))); m2 <- R$fits[[tr$key]]$M2
  tg <- seq(0.01, max(d$time), length.out = 300); S <- hww_surv(m2, tg)
  km <- survfit(Surv(time, status) ~ z, d)
  K <- data.frame(time = km$time, surv = km$surv, arm = rep(c(tr$ctl, tr$trt), km$strata))
  M <- rbind(data.frame(time = tg, surv = S[, "S0"], arm = tr$ctl), data.frame(time = tg, surv = S[, "S1"], arm = tr$trt))
  K$arm <- factor(K$arm, c(tr$ctl, tr$trt)); M$arm <- factor(M$arm, c(tr$ctl, tr$trt))
  pl[[i]] <- ggplot() + geom_step(data = K, aes(time, surv, colour = arm), linewidth = 0.35) +
    geom_line(data = M, aes(time, surv, colour = arm), linewidth = 0.9, alpha = 0.85) +
    scale_colour_manual(values = unname(PAL[c("control", "treated")])) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Months", y = "Survival", title = tr$label, tag = letters[i]) +
    theme_paper() + theme(legend.position = c(0.98, 0.98), legend.justification = c(1, 1))
}
rot <- read.csv(ext("rotterdam.csv")); rot$years <- rot$dtime / 365.25
r5 <- transform(rot, t5 = pmin(years, 5), d5 = as.integer(death == 1 & years <= 5))
kmf <- survfit(Surv(years, death) ~ 1, rot); tx <- seq(0.05, 15, length.out = 300)
fw <- flexsurv::flexsurvreg(Surv(t5, d5) ~ 1, data = r5, dist = "weibull")
X <- rbind(data.frame(time = tx, surv = drop(hww_surv(R$ex_a2, tx)), model = "HWW"),
           data.frame(time = tx, surv = summary(fw, t = tx, ci = FALSE)[[1]]$est, model = "Weibull"))
pl[[6]] <- ggplot() + annotate("rect", xmin = 5, xmax = 15, ymin = -Inf, ymax = Inf, fill = "grey92") +
  geom_step(data = data.frame(time = kmf$time, surv = kmf$surv), aes(time, surv), colour = "grey40", linewidth = 0.35) +
  geom_line(data = X, aes(time, surv, colour = model), linewidth = 0.9) +
  scale_colour_manual(values = c(HWW = "#009E73", Weibull = "#D55E00")) +
  annotate("text", x = 10, y = 0.97, label = "extrapolated", size = 2.5, colour = "grey30") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Years", y = "Survival", title = "Rotterdam cohort: extrapolation", tag = "f") +
  theme_paper() + theme(legend.position = c(0.02, 0.02), legend.justification = c(0, 0))
f3 <- wrap_plots(pl, ncol = 3) +
  plot_annotation(caption = "Thin steps: Kaplan-Meier. Thick lines: HWW three-regime model (t_M = 6). Panel f: grey steps, Kaplan-Meier from full follow-up.",
                  theme = theme(plot.caption = element_text(size = 7, hjust = 0)))
save_fig(f3, "Fig3_survival_fits.png", height = 5.2)

## ---------------------------------------------------------------------
## Figure 4: hazard ratio over time with simultaneous band and crossing set
## ---------------------------------------------------------------------
# Methods: Fig4_hazard_ratio.png
# 1. HWW three-regime model (t_M = 6) fitted to each reconstructed trial; line = estimated hazard ratio.
# 2. Dark band: 95% Scheffe simultaneous band (critical value sqrt(chi^2_3)); dashed lines: pointwise 95%.
# 3. Black steps: Cox model with piecewise-constant effect on 0-3, 3-9 and over 9 months, with 95% intervals.
# 4. Orange bar under the axis: zero-location confidence set {t in [1, tau]: band contains HR = 1}.
pl4 <- list()
for (i in seq_len(nrow(R$trials))) {
  tr <- R$trials[i, ]; d <- read.csv(ext(paste0(tr$key, ".csv"))); m2 <- R$fits[[tr$key]]$M2
  tg <- exp(seq(log(0.5), log(min(max(d$time), 24)), length.out = 300))
  bs <- hww_band(m2, tg); bp <- hww_band(m2, tg, type = "pointwise")
  cp <- cox_pw(d); cp$to <- pmin(cp$to, max(tg))
  cs <- hww_crossing_set(m2, window = c(CROSS_LOWER, tr$tau))
  yl <- c(0.2, 4)
  g <- ggplot() + geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) +
    geom_ribbon(data = bs, aes(time, ymin = pmax(exp(lower), yl[1]), ymax = pmin(exp(upper), yl[2])), fill = "#009E73", alpha = 0.22) +
    geom_line(data = bp, aes(time, exp(lower)), linetype = "dashed", colour = "#009E73", linewidth = 0.35) +
    geom_line(data = bp, aes(time, exp(upper)), linetype = "dashed", colour = "#009E73", linewidth = 0.35) +
    geom_line(data = bs, aes(time, exp(log_hr)), colour = "#009E73", linewidth = 0.9) +
    geom_segment(data = cp, aes(x = from, xend = to, y = exp(log_hr), yend = exp(log_hr)), linewidth = 0.6) +
    geom_rect(data = cp, aes(xmin = from, xmax = to, ymin = pmax(exp(log_hr - 1.96 * se), yl[1]), ymax = pmin(exp(log_hr + 1.96 * se), yl[2])),
              fill = NA, colour = "black", linewidth = 0.25, linetype = "dotted")
  if (nrow(cs$intervals))
    g <- g + geom_segment(data = cs$intervals, aes(x = start, xend = end, y = yl[1] * 1.08, yend = yl[1] * 1.08),
                          colour = "#D55E00", linewidth = 2)
  pl4[[i]] <- g + scale_y_log10(limits = yl, breaks = c(0.25, 0.5, 1, 2, 4), labels = c("0.25", "0.5", "1", "2", "4")) +
    labs(x = "Months", y = "Hazard ratio", title = tr$label, tag = letters[i]) + theme_paper()
}
f4 <- wrap_plots(pl4, ncol = 3) + plot_annotation(caption = paste(
  "Green line: HWW three-regime estimate (t_M = 6). Shaded: 95% simultaneous (Scheffe) band. Dashed: 95% pointwise interval.",
  "Black steps with dotted boxes: piecewise Cox estimate and 95% CI. Orange bar: zero-location set for possible crossings in [1, tau].", sep = "\n"),
  theme = theme(plot.caption = element_text(size = 7, hjust = 0)))
save_fig(f4, "Fig4_hazard_ratio.png", height = 5.2)
cat("figures done\n")
