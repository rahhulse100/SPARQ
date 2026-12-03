test_that("confidence sequence records every look and conservatively counts failures", {
  comparisons <- data.frame(
    status = c(rep("ok", 99), "failed"),
    instability = c(rep(0.01, 99), NA_real_)
  )
  sequence <- sparq_reliability_confidence_sequence(
    comparisons,
    tolerance = 0.05,
    required_reliability = 0.80,
    confidence = 0.95
  )

  expect_equal(nrow(sequence), 100)
  expect_equal(sequence$n_attempted[100], 100)
  expect_equal(sequence$n_failed[100], 1)
  expect_equal(sequence$n_preserved[100], 99)
  expect_true(all(sequence$lower_confidence_bound >= 0))
  expect_true(all(sequence$upper_confidence_bound <= 1))
  expect_equal(sequence$method[100], "beta_binomial_mixture_confidence_sequence")
})

test_that("adaptive reliability uses an anytime-valid confidence sequence", {
  set.seed(102)
  spots <- data.frame(value = rnorm(40), x = runif(40), y = runif(40))
  fit <- sparq_assess_adaptive(
    data = spots,
    analysis_function = function(x) mean(x$value),
    comparator = sparq_compare_scalar,
    reliability_tolerance = 1,
    required_reliability = 0.5,
    reliability_confidence = 0.8,
    preset = "quick",
    max_iterations = 6,
    min_iterations = 3,
    batch_size = 3,
    instability_bootstrap_B = 10,
    verbose = FALSE,
    seed = 12
  )

  expect_true(is.data.frame(fit$reliability_confidence_sequence))
  expect_equal(
    fit$reliability_decision$method,
    "beta_binomial_mixture_confidence_sequence"
  )
  expect_equal(fit$adaptive_decision$decision_mode, "reliability_certificate")
})

test_that("median precision intervals are simultaneous over declared looks", {
  interval <- SPARQ:::.sparq_sequential_median_interval(
    values = rep(0.25, 30), confidence = 0.95,
    look_index = 1, max_looks = 48
  )

  expect_equal(interval$estimate, 0.25)
  expect_equal(interval$lower, 0.25)
  expect_equal(interval$upper, 0.25)
  expect_equal(interval$half_width, 0)
  expect_equal(interval$simultaneous_confidence, 0.95)
  expect_equal(interval$max_looks, 48)
  expect_gt(interval$pointwise_confidence, 0.95)
  expect_equal(interval$method,
    "bonferroni_order_statistic_median_sequence")
})

test_that("precision mode reports maximum iterations without a binary label", {
  data <- data.frame(value = seq_len(100))
  fit <- sparq_assess_adaptive(
    data = data,
    analysis_function = function(x) mean(x$value),
    comparator = sparq_compare_scalar,
    retention = 0.5,
    target_half_width = 1e-12,
    min_iterations = 10,
    batch_size = 5,
    max_iterations = 10,
    instability_bootstrap_B = 20,
    verbose = FALSE,
    seed = 121
  )

  expect_equal(fit$adaptive_decision$decision_mode, "precision")
  expect_equal(fit$adaptive_decision$decision,
    "maximum_iterations_reached")
  expect_equal(fit$adaptive_decision$stop_reason,
    "maximum_iterations_reached")
  expect_false(fit$summary$precision_target_met)
  expect_equal(fit$adaptive_decision$n_attempted, 10)
})
