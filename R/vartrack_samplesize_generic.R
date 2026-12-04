##' Calculate sample size needed for estimating an arbitrary function of the variant growth advantage assuming periodic sampling
##'
##' This function calculates the per-timestep sample size needed for estimating a quantity
##' \eqn{g(r)} that depends on the logistic growth rate (growth advantage) \eqn{r} of a variant,
##' given a desired confidence and desired relative precision in the estimate of \eqn{g(r)}, and either
##' a desired time at which to estimate it or a prevalence by which to estimate it.
##' It assumes a periodic sampling strategy, where samples are collected at regular intervals (time steps),
##' and that the growth rate is estimated by maximum likelihood from all samples available. The variance
##' of the estimate of \eqn{g(r)} is approximated with the delta method, using the derivative `dg_dr`
##' supplied by the user.
##'
##' The growth and prevalence calculators are special cases of this function. For example,
##' `vartrack_samplesize_prev_cont()` corresponds to `g = function(t, p0_v1, r_v1) varfreq_freq_logistic(t, p0_v1, r_v1)`
##' and `dg_dr = function(t, p0_v1, r_v1) t * q * (1 - q)`, where `q = varfreq_freq_logistic(t, p0_v1, r_v1)`.
##'
##' @param r_v1 logistic growth rate
##' @param p0_v1 initial variant prevalence when sampling begins (# introductions / infected population size)
##' @param g function to compute the quantity of interest \eqn{g(r)}. A function with
##' arguments `(t, p0_v1, r_v1)` returning a numeric scalar, where `t` is the time of estimation and `p0_v1` is the
##' true (unbiased) initial variant prevalence. Functions that do not depend on some of these arguments must still accept them
##' @param dg_dr derivative of the quantity of interest \eqn{g} with respect to the growth rate. A function with
##' arguments `(t, p0_v1, r_v1)`.
##' @param t time step number (e.g., days) at which \eqn{g(r)} should be estimated. Default = NA (either `'t'` or `'p_v1'` should be provided, not both)
##' @param p_v1 the true variant prevalence at which \eqn{g(r)} should be estimated. Sampling is assumed to occur up to the last time step before the variant's true prevalence reaches this value, regardless of `c_ratio`, and `dg_dr` is evaluated at the (non-integer) time this prevalence is reached. Default = NA (either `'t'` or `'p_v1'` should be provided, not both)
##' @param prob desired confidence in the estimate of \eqn{g(r)}. Default = 0.95
##' @param precision desired precision in the estimate of \eqn{g(r)}, relative to \eqn{g(r)} (e.g., 0.15 for an estimate
##' within 15% of the true value), i.e., the half-width of the confidence interval divided by \eqn{g(r)}. If \eqn{g(r)} is negative the absolute value is used. Default = 0.15
##' @param omega probability of sequencing (or other characterization) success. Default = 1
##' @param c_ratio coefficient of detection ratio, calculated as the ratio of the coefficients of variant 1 to variant 2. Default = 1 (no bias)
##' @param tau turnaround time, i.e., the number of time steps between sample collection and when results are available. Default = 0
##' @return scalar of expected sample size per timestep
##'
##' @author B. K. M. Case
##'
##' @examples
##' # relative reproductive number (transmission advantage) of the variant, assuming both
##' # variants share a fixed generation time Tg (in time steps; ~5 days for pre-Omicron
##' # SARS-CoV-2, ~3 days for Omicron): R_v1 / R_v2 = exp(r_v1 * Tg)
##' Tg <- 5
##' vartrack_samplesize_generic(r_v1 = 0.12, p0_v1 = 1/10000,
##'     g = function(t, p0_v1, r_v1) exp(r_v1 * Tg),
##'     dg_dr = function(t, p0_v1, r_v1) Tg * exp(r_v1 * Tg),
##'     t = 40, precision = 0.1, omega = 0.8)
##'
##' # doubling time of the variant-to-other odds, log(2) / r_v1, by the time the variant
##' # reaches 5% true prevalence
##' vartrack_samplesize_generic(r_v1 = 0.12, p0_v1 = 1/10000,
##'     g = function(t, p0_v1, r_v1) log(2) / r_v1,
##'     dg_dr = function(t, p0_v1, r_v1) -log(2) / r_v1^2,
##'     p_v1 = 0.05, omega = 0.8, c_ratio = 1.37, tau = 2)
##'
##' @family variant tracking functions
##'
##' @export


vartrack_samplesize_generic <- function(r_v1, p0_v1, g, dg_dr, t = NA, p_v1 = NA, 
    prob = 0.95,  precision=0.15, 
    omega = 1, c_ratio = 1, tau = 0) {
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

    if (!all(is.function(g), is.function(dg_dr)))
        stop("g and dg_dr must be functions with arguments (t, p0_v1, r_v1).")
    if (!all(is.numeric(precision), length(precision) == 1, precision > 0))
        stop("Desired precision must be a numeric scalar greater than zero.")
    if (!all(is.numeric(prob), prob > 0 & prob < 1))
        stop("Desired confidence must be numeric and between 0 and 1.")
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

    # g(r) is estimated at t_est using results observed up to t_obs
    if (is.na(t)) {
        t_est <- varfreq_time_logistic(p_v1, p0_v1, r_v1, c_ratio = 1)
        t_obs <- floor(t_est)
    } else {
        t_est <- t
        t_obs <- t
    }

    if (t_obs - tau < 1)
        stop("At least two time steps of results must be available before the time of estimation (t - tau >= 1).")

    deriv <- dg_dr(t_est, p0_v1, r_v1)
    if (!all(is.numeric(deriv), length(deriv) == 1, is.finite(deriv)))
        stop("dg_dr must return a finite numeric scalar.")
    g_est <- g(t_est, p0_v1, r_v1)
    if (!all(is.numeric(g_est), length(g_est) == 1, is.finite(g_est), g_est != 0))
        stop("g must return a finite, non-zero numeric scalar.")

    p0_star <- varfreq_obs_freq(p0_v1, c_ratio)
    v <- var_growth_rate(t_obs - tau, p0_star, r_v1) * deriv^2
    Z <- stats::qnorm(1 - ((1 - prob)/2))
    n <- ((Z/(precision*abs(g_est)))^2) * v
    n_samples <- n/omega
    return(n_samples)
}
