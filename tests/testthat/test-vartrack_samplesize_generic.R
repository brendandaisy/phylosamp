prev <- function(t, p0_v1, r_v1) varfreq_freq_logistic(t, p0_v1, r_v1)
dprev <- function(t, p0_v1, r_v1) {
    q <- varfreq_freq_logistic(t, p0_v1, r_v1)
    t * q * (1 - q)
}

test_that("vartrack_samplesize_generic input arguments are valid", {

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev,
        dg_dr = dprev), "must be provided")

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev,
        dg_dr = dprev, t = 8, p_v1 = 0.03), "either")

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev,
        dg_dr = 2, t = 8), "functions")

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = 0.5,
        dg_dr = dprev, t = 8), "functions")

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev,
        dg_dr = dprev, t = 8, precision = 0), "precision")

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev,
        dg_dr = function(t, p0_v1, r_v1) c(1, 2), t = 8), "scalar")

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000,
        g = function(t, p0_v1, r_v1) 0, dg_dr = dprev, t = 8), "non-zero")

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000,
        g = function(t, p0_v1, r_v1) Inf, dg_dr = dprev, t = 8), "non-zero")

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000,
        g = function(t, p0_v1, r_v1) c(1, 2), dg_dr = dprev, t = 8), "non-zero")

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev,
        dg_dr = dprev, t = 8, prob = 0))

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1.5, g = prev,
        dg_dr = dprev, t = 8))

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev,
        dg_dr = dprev, t = 8, omega = 0))

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev,
        dg_dr = dprev, t = 8, c_ratio = "invalid"))

    expect_error(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev,
        dg_dr = dprev, p_v1 = 0.03, tau = 6), "tau")
})

test_that("vartrack_samplesize_generic return object is valid double", {

    expect_type(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev,
        dg_dr = dprev, t = 8), "double")
})

test_that("vartrack_samplesize_generic reproduces the growth, prevalence, and dominance calculators", {

    r <- 0.84
    p0 <- 1/10000

    # g(r) = r
    expect_equal(vartrack_samplesize_generic(r_v1 = r, p0_v1 = p0,
        g = function(t, p0_v1, r_v1) r_v1, dg_dr = function(t, p0_v1, r_v1) 1,
        t = 8, omega = 0.8, c_ratio = 1.37, tau = 1),
        vartrack_samplesize_growth(r_v1 = r, p0_v1 = p0, t = 8, omega = 0.8, c_ratio = 1.37,
            tau = 1))

    # g(r) = true prevalence, by time or by prevalence
    expect_equal(vartrack_samplesize_generic(r_v1 = r, p0_v1 = p0, g = prev, dg_dr = dprev,
        t = 8, precision = 0.25),
        vartrack_samplesize_prev_cont(r_v1 = r, p0_v1 = p0, t = 8, precision = 0.25))

    expect_equal(vartrack_samplesize_generic(r_v1 = r, p0_v1 = p0, g = prev, dg_dr = dprev,
        p_v1 = 0.03, c_ratio = 1.37, tau = 1),
        vartrack_samplesize_prev_cont(r_v1 = r, p0_v1 = p0, p_v1 = 0.03, c_ratio = 1.37, tau = 1))

    # g(r) = dominance time, with the dominance precision converted to a relative precision
    r <- 0.12
    t_dom <- varfreq_time_logistic(0.5, p0, r)
    dom_err <- log((1 + 0.15)/(1 - 0.15))/r
    expect_equal(vartrack_samplesize_generic(r_v1 = r, p0_v1 = p0,
        g = function(t, p0_v1, r_v1) log(1/p0_v1 - 1)/r_v1,
        dg_dr = function(t, p0_v1, r_v1) -log(1/p0_v1 - 1)/r_v1^2,
        t = 40, precision = dom_err/t_dom),
        vartrack_samplesize_dominance(r_v1 = r, p0_v1 = p0, t = 40))
})

test_that("vartrack_samplesize_generic uses the magnitude of negative g(r)", {

    n <- vartrack_samplesize_generic(r_v1 = 0.12, p0_v1 = 1/10000,
        g = function(t, p0_v1, r_v1) log(2)/r_v1,
        dg_dr = function(t, p0_v1, r_v1) -log(2)/r_v1^2, t = 40)

    expect_equal(vartrack_samplesize_generic(r_v1 = 0.12, p0_v1 = 1/10000,
        g = function(t, p0_v1, r_v1) -log(2)/r_v1,
        dg_dr = function(t, p0_v1, r_v1) log(2)/r_v1^2, t = 40), n)
})

test_that("vartrack_samplesize_generic sample size scales with precision and sequencing success", {

    n <- vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev, dg_dr = dprev,
        t = 8)

    expect_equal(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev,
        dg_dr = dprev, t = 8, precision = 0.075), 4 * n)
    expect_equal(vartrack_samplesize_generic(r_v1 = 0.84, p0_v1 = 1/10000, g = prev,
        dg_dr = dprev, t = 8, omega = 0.5), 2 * n)
})
