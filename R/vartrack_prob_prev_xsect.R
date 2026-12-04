##' Calculate confidence in a variant estimate assuming cross-sectional sampling
##'
##' This function calculates the probability of accurately estimating variant prevalence
##' given a given a sample size and desired precision in the variant prevalence estimate,
##' and assuming a single, cross-sectional sample of detected infections.
##' By default, precision is relative to the observed variant prevalence, which differs from the
##' true prevalence when `c_ratio` is not 1. Setting `c_ratio_adjust = TRUE` instead gives the probability
##' that the bias-corrected estimate of the true prevalence reaches the desired precision.
##'
##' @param p_v1 variant prevalence (proportion)
##' @param n sample size
##' @param omega probability of sequencing (or other characterization) success
##' @param precision desired precision in variant prevalence estimate
##' @param c_ratio coefficient of detection ratio, calculated as the ratio of the coefficients of variant 1 to variant 2. Default = 1 (no bias)
##' @param c_ratio_adjust if TRUE, precision is relative to the true variant prevalence, assuming the observed prevalence will be corrected for detection bias using the known `c_ratio`. If FALSE, precision is relative to the observed (biased) variant prevalence. Has no effect when `c_ratio = 1`. Default = FALSE
##' @return scalar of expected sample size
##'
##' @author Shirlee Wohl, Elizabeth C. Lee, Bethany L. DiPrete, and Justin Lessler
##'
##' @examples
##' vartrack_prob_prev_xsect(p_v1 = 0.1, n = 200, precision = 0.1, omega = 0.8, c_ratio = 1)
##'
##' # precision relative to the true prevalence, given detection bias
##' vartrack_prob_prev_xsect(p_v1 = 0.1, n = 200, precision = 0.1, omega = 0.8, c_ratio = 2,
##' c_ratio_adjust = TRUE)
##'
##' @family variant prevalence estimation functions
##' @family variant tracking functions
##'
##' @export


vartrack_prob_prev_xsect <- function(p_v1, n, omega, precision, c_ratio = 1, c_ratio_adjust = FALSE) {
  if (!all(is.numeric(p_v1), p_v1 > 0 & p_v1 < 1)) stop("Variant prevalence must be numeric and between 0 and 1.")
  if (!all(is.numeric(n), n > 0)) stop("Sample size must be numeric and greater than 0.")
  if (!all(is.numeric(omega), omega > 0 & omega <= 1)) stop("Probability of characterization success must be numeric and between 0 and 1.")
  if (!all(is.numeric(precision), precision > 0 & precision < 1)) stop("Desired precision must be numeric and between 0 and 1.")
  if (!all(is.numeric(c_ratio), c_ratio > 0)) stop("Coefficient of detection ratio must be numeric and greater than 0.")
  if (!is.logical(c_ratio_adjust) || length(c_ratio_adjust) != 1 || is.na(c_ratio_adjust)) stop("c_ratio_adjust must be TRUE or FALSE.")

  p_star <- varfreq_obs_freq(p_v1, c_ratio)
  n_star <- n * omega
  z <- sqrt( (n_star * ((p_star*precision)^2) ) / (p_star * (1-p_star)) )
  # correcting the observed prevalence for detection bias scales its relative error
  # by a factor of 1 + (c_ratio - 1) * p_v1 (delta method)
  if (c_ratio_adjust) z <- z / (1 + (c_ratio - 1) * p_v1)
  prob <- 1 - (2*(1-stats::pnorm(z)))
  return(prob)
}
