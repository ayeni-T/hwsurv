#' hwsurv: Hazard-Weighted Weibull Regression for Non-Proportional Hazards
#'
#' Three-regime treatment-effect regression for non-proportional hazards with a
#' hazard-weighted Weibull (HWW) or other parametric baseline. The main steps
#' are: fit the model with \code{\link{hww_reg}}; report hazard ratios at
#' prespecified anchor times with \code{\link{hww_theta}} and
#' \code{\link{hww_simultaneous}}; classify their ordering with
#' \code{\link{hww_classify}}; assess crossings with
#' \code{\link{hww_crossing_set}}; summarize the absolute scale with
#' \code{\link{hww_survdiff}} and \code{\link{hww_rmst_intervals}}; and examine
#' sensitivity to the transition time and the baseline with
#' \code{\link{hww_tm_boot}}, \code{\link{hww_tm_average}} and
#' \code{\link{hww_baseline_average}}.
#'
#' @section Data:
#' The directory \code{extdata} contains reconstructed individual patient data
#' (columns \code{time} in months, \code{status}, \code{z} with 1 for the
#' immunotherapy arm) for IMvigor211 overall survival (\code{imvigor211_os.csv};
#' Gorfine, Schlesinger and Hsu, 2020), CheckMate 057 overall and
#' progression-free survival, KEYNOTE-024 progression-free survival and
#' CheckMate 017 overall survival (from the KMDATA database), and the Rotterdam
#' breast cancer data (\code{rotterdam.csv}, as in the \pkg{survival} package).
#' Read them with
#' \code{read.csv(system.file("extdata", "checkmate057_os.csv", package = "hwsurv"))}.
#'
#' @references Ayeni, T. M., Zhao, Y. and Nadarajah, S. Finite-time hazard
#'   ratios, ordering and crossing inference under nonproportional hazards: a
#'   three-regime regression model with application to immunotherapy trials.
#'   Manuscript in preparation.
#' @keywords internal
"_PACKAGE"
