
test_that("vartrack_samplesize_prev_xsect input arguments are valid", {

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0, prob = 0.4, omega = 0.9,
        precision = 0.05, c_ratio = 1))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 1.1, prob = 0.9, omega = 0.9,
        precision = 0.05, c_ratio = 1))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = Inf, prob = 0.7, omega = 0.9,
        precision = 0.05, c_ratio = 1))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.2, prob = -0.2, omega = 0.9,
        precision = 0.05, c_ratio = 1.3))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.2, prob = 1, omega = 0.9,
        precision = 0.05, c_ratio = 1.5))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.2, prob = "invalid", omega = 0.9,
        precision = 0.05, c_ratio = 0.9))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.2, prob = 0.8, omega = "invalid",
        precision = 0.05, c_ratio = 0.9))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.2, prob = 0.8, omega = -0.9,
        precision = 0.05, c_ratio = 0.9))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.2, prob = 0.8, omega = 1.9,
        precision = 0.05, c_ratio = 0.9))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.2, prob = 0.95, omega = 0.9,
        precision = 0, c_ratio = 1.3))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.2, prob = 0.95, omega = 0.9,
        precision = 1.2, c_ratio = 1.5))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.2, prob = 0.95, omega = 0.9,
        precision = "invalid", c_ratio = 0.9))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.1, prob = 0.3, omega = 0.9,
        precision = 0.05, c_ratio = 0))

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.1, prob = 0.2, omega = 0.9,
        precision = 0.05, c_ratio = "invalid"))
})

test_that("vartrack_samplesize_prev_xsect return object is valid double", {

    expect_type(vartrack_samplesize_prev_xsect(p_v1 = 0.2, prob = 0.9, precision = 0.02,
        omega = 0.9, c_ratio = 1.5), "double")
})

test_that("vartrack_samplesize_prev_xsect manuscript results remain valid", {

    expect_equal(ceiling(vartrack_samplesize_prev_xsect(p_v1 = 0.1, prob = 0.95,
        precision = 0.25, omega = 1, c_ratio = 1)), 554)

    expect_equal(ceiling(vartrack_samplesize_prev_xsect(p_v1 = 0.1, prob = 0.95,
        precision = 0.25, omega = 1, c_ratio = 1/0.84)), 465)
})

test_that("vartrack_samplesize_prev_xsect c_ratio_adjust argument is valid", {

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.1, prob = 0.95, precision = 0.25,
        omega = 1, c_ratio = 2, c_ratio_adjust = "invalid"), "c_ratio_adjust")

    expect_error(vartrack_samplesize_prev_xsect(p_v1 = 0.1, prob = 0.95, precision = 0.25,
        omega = 1, c_ratio = 2, c_ratio_adjust = NA), "c_ratio_adjust")
})

test_that("vartrack_samplesize_prev_xsect c_ratio_adjust has no effect without detection bias", {

    expect_equal(vartrack_samplesize_prev_xsect(p_v1 = 0.1, prob = 0.95, precision = 0.25,
        omega = 0.8, c_ratio = 1, c_ratio_adjust = TRUE),
        vartrack_samplesize_prev_xsect(p_v1 = 0.1, prob = 0.95, precision = 0.25,
        omega = 0.8, c_ratio = 1))
})

test_that("vartrack_samplesize_prev_xsect c_ratio_adjust scales sample size by squared relative error factor", {

    n <- vartrack_samplesize_prev_xsect(p_v1 = 0.3, prob = 0.95, precision = 0.25, omega = 1,
        c_ratio = 2)

    expect_equal(vartrack_samplesize_prev_xsect(p_v1 = 0.3, prob = 0.95, precision = 0.25,
        omega = 1, c_ratio = 2, c_ratio_adjust = TRUE), n * (1 + 0.3)^2)

    expect_lt(vartrack_samplesize_prev_xsect(p_v1 = 0.3, prob = 0.95, precision = 0.25,
        omega = 1, c_ratio = 0.5, c_ratio_adjust = TRUE),
        vartrack_samplesize_prev_xsect(p_v1 = 0.3, prob = 0.95, precision = 0.25,
        omega = 1, c_ratio = 0.5))
})

test_that("vartrack_samplesize_prev_xsect c_ratio_adjust matches true prevalence derivation", {

    # n = Z^2 (1 + (c - 1) p)^2 (1 - p) / (c precision^2 p)
    expect_equal(ceiling(vartrack_samplesize_prev_xsect(p_v1 = 0.1, prob = 0.95,
        precision = 0.25, omega = 1, c_ratio = 1/0.84, c_ratio_adjust = TRUE)), 483)
})
