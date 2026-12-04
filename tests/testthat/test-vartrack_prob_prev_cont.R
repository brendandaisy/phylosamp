test_that("vartrack_prob_prev_cont input arguments are valid", {

    expect_error(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 1000), "must be provided")

    expect_error(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 1000, t = 8,
        p_v1 = 0.03), "either")

    expect_error(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 0, t = 8))

    expect_error(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 1000, t = 8,
        precision = "invalid"))

    expect_error(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 1000, p_v1 = 0))

    expect_error(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 1000, t = 8,
        omega = 0))

    expect_error(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1.5, n = 1000, t = 8))

    expect_error(vartrack_prob_prev_cont(r_v1 = "invalid", p0_v1 = 1/10000, n = 1000, t = 8))

    expect_error(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 1000, t = 8,
        c_ratio = "invalid"))

    expect_error(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 1000, p_v1 = 0.03,
        tau = 6), "tau")
})

test_that("vartrack_prob_prev_cont return object is a valid probability", {

    p <- vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 1000, t = 8)
    expect_type(p, "double")
    expect_gt(p, 0)
    expect_lt(p, 1)
})

test_that("vartrack_prob_prev_cont is the inverse of vartrack_samplesize_prev_cont", {

    n <- vartrack_samplesize_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, t = 8, prob = 0.9,
        precision = 0.2, omega = 0.8, c_ratio = 1.37, tau = 1)
    expect_equal(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = n, t = 8,
        precision = 0.2, omega = 0.8, c_ratio = 1.37, tau = 1), 0.9)

    n <- vartrack_samplesize_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, p_v1 = 0.03)
    expect_equal(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = n, p_v1 = 0.03), 0.95)
})

test_that("vartrack_prob_prev_cont confidence increases with sample size and decreases with turnaround time", {

    p <- vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 1000, t = 8)

    expect_gt(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 2000, t = 8), p)
    expect_lt(vartrack_prob_prev_cont(r_v1 = 0.84, p0_v1 = 1/10000, n = 1000, t = 8, tau = 2), p)
})
