test_that("ranked result adapter is explicit and deterministic", {
  method_table <- data.frame(
    gene = c("g3", "g1", "g2"),
    statistic = c(2, 5, 5),
    stringsAsFactors = FALSE
  )
  expect_equal(
    sparq_ranked_result(method_table, "gene", "statistic"),
    c("g1", "g2", "g3")
  )
  expect_equal(
    sparq_ranked_result(c(g3 = 2, g1 = 5, g2 = 5)),
    c("g1", "g2", "g3")
  )
  expect_error(sparq_ranked_result(method_table), "feature_col")
  expect_error(
    sparq_ranked_result(transform(method_table, statistic = NA_real_),
      "gene", "statistic"),
    "finite numeric"
  )
})

test_that("ranked comparator enforces one method-agnostic output contract", {
  full <- c("g1", "g2", "g3", "g4")
  perturbed <- c("g2", "g1", "g5", "g4")
  x <- sparq_compare_ranked(full, perturbed, k = 3)

  expect_equal(x$jaccard, 0.5)
  expect_equal(x$replacement, 1 / 3)
  expect_equal(x$n_top_intersection, 2)
  expect_equal(x$candidate_jaccard, 3 / 5)
  expect_error(
    sparq_compare_ranked(data.frame(gene = full), perturbed, k = 3),
    "sparq_ranked_result"
  )
  expect_error(
    sparq_compare_ranked(full[1:2], perturbed, k = 3),
    "contains 2 features but k = 3"
  )
  expect_error(
    sparq_compare_ranked(c(g1 = 4, g2 = 3, g3 = 2), perturbed, k = 3),
    "named score vector"
  )
})
