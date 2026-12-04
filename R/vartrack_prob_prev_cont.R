##' Calculate confidence in a variant prevalence estimate given a per-timestep sample size assuming periodic sampling
##'
##' This function calculates the probability of estimating variant prevalence within a desired
##' precision, given a per-timestep sample size and either a time at which to estimate prevalence
##' or a prevalence by which to estimate it.
##' It assumes a periodic sampling strategy, where samples are collected at regular intervals (time steps),
##' and that prevalence is estimated from a logistic growth model fit to all samples available.
##' This is the inverse of [vartrack_samplesize_prev_cont()].
##'
##' @param r_v1 logistic growth rate
##' @param p0_v1 initial variant prevalence when sampling begins (# introductions / infected population size)
##' @param n per-timestep (e.g., per day) sample size
##' @param t time step number (e.g., days) at which the true variant prevalence should be estimated. Default = NA (either `'t'` or `'p_v1'` should be provided, not both)
##' @param p_v1 the true variant prevalence at which variant prevalence should be estimated. Sampling is assumed to occur up to the last time step before the variant's true prevalence reaches this value, regardless of `c_ratio`. Default = NA (either `'t'` or `'p_v1'` should be provided, not both)
##' @param precision desired precision in variant prevalence estimate, relative to the true variant prevalence at the time of estimation. Default = 0.15
##' @param omega probability of sequencing (or other characterization) success. Default = 1
##' @param c_ratio coefficient of detection ratio, calculated as the ratio of the coefficients of variant 1 to variant 2. Default = 1 (no bias)
##' @param tau turnaround time, i.e., the number of time steps between sample collection and when results are available. Default = 0
##' @return scalar giving the probability (confidence) that the prevalence estimate is within the desired precision
##'
##' @author B. K. M. Case
##'
##' @examples
##' vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 1000, t = 8, omega = 0.8)
##'
##' vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 5000, p_v1 = 0.03,
##' precision = 0.15, omega = 0.8, c_ratio = 1.37, tau = 1)
##'
##' @family variant prevalence estimation functions
##' @family variant tracking functions
##'
##' @export


vartrack_prob_prev_cont <- function(r_v1, p0_v1, n, t = NA, p_v1 = NA, precision = 0.15, omega = 1,
    c_ratio = 1, tau = 0) {
    if (is.na(t) & is.na(p_v1))
        stop("Either time of estimation or estimation prevalence must be provided.")
    if (!is.na(t) & !is.na(p_v1))
        stop("Please provide either a desired time of estimation OR desired prevalence.")

    if (!is.na(t)) {
        if (!is.numeric(t))
            stop("Time step must be numeric.")
    }

    if (!is.na(p_v1)) {
        if (!all(is.numeric(p_v1), p_v1 > 0 & p_v1 < 1))
            stop("Variant prevalence must be numeric and between 0 and 1.")
    }

    if (!all(is.numeric(n), n > 0))
        stop("Number of samples per timestep must be numeric and greater than zero.")
    if (!all(is.numeric(precision), precision > 0 & precision < 1))
        stop("Desired precision must be numeric and between 0 and 1.")
    if (!all(is.numeric(p0_v1), p0_v1 > 0 & p0_v1 < 1))
        stop("Initial variant prevalence must be numeric and between 0 and 1.")
    if (!all(is.numeric(omega), omega > 0 & omega <= 1))
        stop("Sequencing success rate must be numeric and between 0 and 1.")
    if (!all(is.numeric(r_v1), r_v1 != 0))
        stop("Growth rate must be numeric and non-zero.")
    if (!all(is.numeric(c_ratio), c_ratio > 0))
        stop("Coefficient of detection ratio must be numeric and greater than 0.")
    if (!all(is.numeric(tau), tau >= 0))
        stop("Turnaround time must be numeric and non-negative.")

    # prevalence is estimated at t_est using results observed up to t_obs
    if (is.na(t)) {
        t_est <- varfreq_time_logistic(p_v1, p0_v1, r_v1, c_ratio = 1)
        t_obs <- floor(t_est)
    } else {
        t_est <- t
        t_obs <- t
        p_v1 <- varfreq_freq_logistic(t, p0_v1, r_v1, c_ratio = 1)
    }

    if (t_obs - tau < 1)
        stop("At least two time steps of results must be available before the time of estimation (t - tau >= 1).")

    p0_star <- varfreq_obs_freq(p0_v1, c_ratio)
    v <- var_growth_rate(t_obs - tau, p0_star, r_v1) * dprev_dgrowth(t_est, p0_v1, r_v1)^2
    z <- precision * p_v1 * sqrt(n * omega / v)
    prob <- 2 * stats::pnorm(z) - 1
    return(prob)
}
