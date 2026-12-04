##' Calculate sample size needed for variant prevalence estimation under cross-sectional sampling
##'
##' This function calculates the sample size needed for estimating variant prevalence
##' given a desired confidence and desired precision in the variant prevalence estimate
##' and assuming a single, cross-sectional sample of detected infections.
##' By default, precision is relative to the observed variant prevalence, which differs from the
##' true prevalence when `c_ratio` is not 1. Setting `c_ratio_adjust = TRUE` instead gives the sample
##' size needed for the bias-corrected estimate of the true prevalence to reach the desired precision.
##'
##' @param p_v1 variant prevalence (proportion)
##' @param prob desired confidence in variant prevalence estimate
##' @param precision desired precision in variant prevalence estimate
##' @param omega probability of sequencing (or other characterization) success
##' @param c_ratio coefficient of detection ratio, calculated as the ratio of the coefficients of variant 1 to variant 2. Default = 1 (no bias)
##' @param c_ratio_adjust if TRUE, precision is relative to the true variant prevalence, assuming the observed prevalence will be corrected for detection bias using the known `c_ratio`. If FALSE, precision is relative to the observed (biased) variant prevalence. Has no effect when `c_ratio = 1`. Default = FALSE
##' @return scalar of sample size
##'
##' @author Shirlee Wohl, Elizabeth C. Lee, Bethany L. DiPrete, and Justin Lessler
##'
##' @examples
##' vartrack_samplesize_prev_xsect(p_v1 = 0.1, prob = 0.95, precision = 0.25, omega = 0.8, c_ratio = 1)
##'
##' # precision relative to the true prevalence, given detection bias
##' vartrack_samplesize_prev_xsect(p_v1 = 0.1, prob = 0.95, precision = 0.25, omega = 0.8,
##' c_ratio = 2, c_ratio_adjust = TRUE)
##'
##' @family variant prevalence estimation functions
##' @family variant tracking functions
##'
##' @export


vartrack_samplesize_prev_xsect <- function(p_v1, prob, precision, omega, c_ratio = 1,
    c_ratio_adjust = FALSE) {
    if (!all(is.numeric(p_v1), p_v1 > 0 & p_v1 < 1))
        stop("Variant prevalence must be numeric and between 0 and 1.")
    if (!all(is.numeric(prob), prob > 0 & prob < 1))
        stop("Desired probability of detection must be numeric and between 0 and 1.")
    if (!all(is.numeric(precision), precision > 0 & precision < 1))
        stop("Desired precision must be numeric and between 0 and 1.")
    if (!all(is.numeric(omega), omega > 0 & omega <= 1))
        stop("Sequencing success rate must be numeric and between 0 and 1.")
    if (!all(is.numeric(c_ratio), c_ratio > 0))
        stop("Coefficient of detection ratio must be numeric and greater than 0")
    if (!is.logical(c_ratio_adjust) || length(c_ratio_adjust) != 1 || is.na(c_ratio_adjust))
        stop("c_ratio_adjust must be TRUE or FALSE.")

    p_star <- varfreq_obs_freq(p_v1, c_ratio)
    Z <- stats::qnorm(1 - ((1 - prob)/2))
    n <- ((Z^2) * p_star * (1 - p_star))/((p_star * precision)^2)

    # correcting the observed prevalence for detection bias scales its relative error
    # by a factor of 1 + (c_ratio - 1) * p_v1 (delta method)
    if (c_ratio_adjust)
        n <- n * (1 + (c_ratio - 1) * p_v1)^2

    n_samples <- n/omega
    return(n_samples)
}
