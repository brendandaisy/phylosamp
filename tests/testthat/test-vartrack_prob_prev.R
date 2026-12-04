test_that("vartrack_prob_prev input arguments are valid", {

    expect_error(vartrack_prob_prev(p_v1 = 0.1, n = 30, omega = 0.9, c_ratio = 1.5, sampling_freq = "fake"),
        "sampling frequency argument")
    expect_error(vartrack_prob_prev(p_v1 = 0.1, n = 30, omega = 0.9, c_ratio = 1.5, sampling_freq = "cont"),
        "not yet implemented")
})

test_that("vartrack_prob_prev return object is valid double", {

    expect_type(vartrack_prob_prev(p_v1 = 0.1, n = 30, omega = 0.9, precision = 0.1, c_ratio = 1.5, sampling_freq = "xsect"), "double")
})


test_that("vartrack_prob_prev passes c_ratio_adjust to cross-sectional calculation", {

    expect_equal(suppressMessages(vartrack_prob_prev(p_v1 = 0.3, n = 100, omega = 1, precision = 0.25,
        c_ratio = 2, sampling_freq = "xsect", c_ratio_adjust = TRUE)),
        vartrack_prob_prev_xsect(p_v1 = 0.3, n = 100, omega = 1, precision = 0.25, c_ratio = 2,
        c_ratio_adjust = TRUE))
})
