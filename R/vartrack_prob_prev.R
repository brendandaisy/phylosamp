##' Calculate confidence in a variant estimate given a sample size
##'
##' This function calculates the probability of accurately estimating variant prevalence
##' given a sample size, desired precision in the variant prevalence estimate, and sampling strategy.
##'
##' @param p_v1 variant prevalence (proportion). For periodic sampling, the true variant prevalence (regardless of `c_ratio`) at which variant prevalence should be estimated. Default = NA (for periodic sampling, either `'t'` or `'p_v1'` should be provided, not both)
##' @param n sample size (per timestep for periodic sampling)
##' @param omega probability of sequencing (or other characterization) success
##' @param precision desired precision in variant prevalence estimate
##' @param c_ratio coefficient of detection ratio, calculated as the ratio of the coefficients of variant 1 to variant 2. Default = 1 (no bias)
##' @param sampling_freq the sampling frequency (must be either 'xsect' or 'cont')
##' @param t time step number (e.g., days) at which prevalence should be estimated (periodic sampling only). Default = NA
##' @param p0_v1 initial variant prevalence when sampling begins (periodic sampling only)
##' @param r_v1 logistic growth rate (periodic sampling only)
##' @param tau turnaround time, i.e., the number of time steps between sample collection and when results are available (periodic sampling only). Default = 0
##' @param c_ratio_adjust if TRUE, precision is relative to the true variant prevalence, assuming the observed prevalence will be corrected for detection bias using the known `c_ratio` (cross-sectional sampling only; periodic sampling always targets the true prevalence). Default = FALSE
##' @return scalar giving the probability (confidence) that the prevalence estimate is within the desired precision
##'
##' @author Shirlee Wohl, Elizabeth C. Lee, Bethany L. DiPrete, and Justin Lessler
##'
##' @examples
##' # Cross-sectional sampling
##' vartrack_prob_prev(p_v1 = 0.1, n = 200, omega = 0.8, precision = 0.1, 
##' c_ratio = 1, sampling_freq = 'xsect')
##'
##' # Periodic sampling
##' vartrack_prob_prev(p_v1 = 0.03, n = 5000, omega = 0.8, precision = 0.15,
##' p0_v1 = 1/10000, r_v1 = 0.84, c_ratio = 1, sampling_freq = 'cont')
##'
##' @family variant prevalence estimation functions
##' @family variant tracking functions
##'
##' @export


vartrack_prob_prev <- function(p_v1 = NA, n, omega, precision, c_ratio = 1, sampling_freq,
    t = NA, p0_v1 = NA, r_v1 = NA, tau = 0, c_ratio_adjust = FALSE) {

    if (sampling_freq == "xsect") {
        message("Calculating confidence in variant estimate assuming single cross-sectional sample")
        out <- vartrack_prob_prev_xsect(p_v1 = p_v1, n = n, omega = omega, precision = precision,
            c_ratio = c_ratio, c_ratio_adjust = c_ratio_adjust)

    } else if (sampling_freq == "cont") {
        if(any(is.na(c(n, precision, omega, p0_v1, r_v1, c_ratio, tau))) | sum(is.na(c(t, p_v1))) %in% c(0,2)) {
            stop("Please specify the correct arguments for the cont method: n, precision, t, p_v1, omega, p0_v1, r_v1, c_ratio, tau.")
        }

        message("Calculating confidence in variant estimate assuming periodic sampling")
        out <- vartrack_prob_prev_cont(r_v1 = r_v1, p0_v1 = p0_v1, n = n, t = t, p_v1 = p_v1,
            precision = precision, omega = omega, c_ratio = c_ratio, tau = tau)

    } else {
        stop("Incorrect sampling frequency argument (please specify 'xsect' or 'cont')")
    }

    return(out)
}
