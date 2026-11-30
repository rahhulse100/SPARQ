test_that("spatial partition comparator is label invariant", {
  edges <- data.frame(source = c("a", "b", "c"), target = c("b", "c", "d"))
  full <- c(a = "tumor", b = "tumor", c = "stroma", d = "stroma")
  rerun <- c(a = "two", b = "two", c = "one", d = "one")
  x <- sparq_compare_spatial_partition(full, rerun, edges)
  y <- sparq_compare_partition(full, rerun, edges)

  expect_equal(x$normalized_vi, 0, tolerance = 1e-14)
  expect_equal(x$edge_disagreement, 0)
  expect_equal(x$ari, 1)
  expect_equal(x$instability, 0, tolerance = 1e-14)
  expect_identical(x$instability_rule,
    "maximum_normalized_vi_and_fixed_graph_edge_disagreement")
  expect_equal(y, x)
})

test_that("authoritative partition instability is the component maximum", {
  edges <- data.frame(
    source = c("a", "b", "c", "d", "a"),
    target = c("b", "c", "d", "e", "e")
  )
  full <- c(a = "A", b = "A", c = "B", d = "B", e = "B")
  rerun <- c(a = "x", b = "x", c = "x", d = "y", e = "y")
  x <- sparq_compare_partition(full, rerun, edges)

  expect_gt(x$normalized_vi, 0)
  expect_gt(x$edge_disagreement, 0)
  expect_equal(x$instability, max(x$normalized_vi, x$edge_disagreement))
  expect_equal(x$n_changed_edge_relations,
    x$edge_disagreement * x$n_evaluation_edges)
})

test_that("spatial partition comparator is domain-method agnostic", {
  edges <- data.frame(source = c("a", "b", "c", "d"), target = c("b", "c", "d", "e"))
  reference <- c(a = "A", b = "A", c = "B", d = "B", e = "B")
  method_one <- c(a = "1", b = "1", c = "2", d = "2", e = "2")
  method_two <- c(a = "tumour", b = "tumour", c = "stroma", d = "stroma", e = "stroma")

  expect_equal(
    sparq_compare_partition(reference, method_one, edges),
    sparq_compare_partition(reference, method_two, edges)
  )
})

test_that("fixed tissue graph is induced rather than rebuilt after loss", {
  edges <- data.frame(
    source = c("a", "b", "c", "d", "a"),
    target = c("b", "c", "d", "e", "e")
  )
  reference <- c(a = "A", b = "A", c = "B", d = "B", e = "B")
  retained <- c(a = "x", b = "x", d = "y", e = "y")
  observed <- sparq_compare_partition(reference, retained, edges)
  explicitly_induced <- sparq_compare_partition(
    reference[names(retained)], retained,
    edges[edges$source %in% names(retained) & edges$target %in% names(retained), , drop = FALSE]
  )

  expect_equal(observed, explicitly_induced)
  expect_equal(observed$n_aligned, length(retained))
})

test_that("global and local components detect different partition damage", {
  edges <- data.frame(source = c("a", "b", "c", "d", "e"), target = c("b", "c", "d", "e", "f"))
  full <- c(a="A", b="A", c="A", d="B", e="B", f="B")
  changed <- c(a="A", b="A", c="B", d="B", e="B", f="B")
  x <- sparq_compare_partition(full, changed, edges)

  expect_gt(x$variation_of_information, 0)
  expect_gt(x$normalized_vi, 0)
  expect_gt(x$edge_disagreement, 0)
  expect_lt(x$ari, 1)
  expect_equal(x$n_full_domains, 2L)
  expect_equal(x$n_perturbed_domains, 2L)
})

test_that("partition comparator validates labels and fixed graph", {
  edges <- data.frame(source = c("a", "b"), target = c("b", "c"))
  labels <- c(a = "A", b = "A", c = "B")
  expect_error(
    sparq_compare_spatial_partition(labels[c("a", "c")], labels[c("a", "c")], edges),
    "No supplied neighborhood edges"
  )
  expect_error(
    sparq_compare_spatial_partition(labels, labels, data.frame(source = "a", target = "b")),
    "lacks aligned spot IDs: c"
  )
  expect_error(
    sparq_compare_spatial_partition(unname(labels), unname(labels), edges),
    "named by unique spot IDs"
  )
  empty_label <- labels; empty_label[["b"]] <- ""
  expect_error(
    sparq_compare_spatial_partition(labels, empty_label, edges),
    "nonmissing, nonempty"
  )
  expect_error(
    sparq_compare_spatial_partition(labels, labels, edges, weights = c(ari=1)),
    "unused argument"
  )
})

test_that("partition comparator drives adaptive procurement and retains outputs", {
  spots <- data.frame(
    spot_id = letters[1:8], x = rep(1:4, each = 2), y = rep(1:2, 4),
    value = c(0, 0, 0, 0, 1, 1, 1, 1)
  )
  edges <- data.frame(source = letters[1:7], target = letters[2:8])
  analysis <- function(x) stats::setNames(ifelse(x$value < 0.5, "low", "high"), x$spot_id)
  x <- sparq_assess_procurement_adaptive(
    data = spots, analysis_function = analysis, output_type = "partition",
    partition_graph = edges, x_col = "x", y_col = "y", retention = 0.75,
    scenarios = "uniform_random", reliability_tolerance = 0.5,
    min_iterations = 2, max_iterations = 2, batch_size = 1, verbose = FALSE
  )
  comparisons <- x$assessments$uniform_random$comparisons
  expect_true(all(c("normalized_vi", "edge_disagreement", "instability", "ari") %in% names(comparisons)))
  expect_equal(comparisons$instability,
    pmax(comparisons$normalized_vi, comparisons$edge_disagreement))
  expect_length(x$assessments$uniform_random$perturbed_results, 2L)
  expect_identical(x$settings$partition_instability_rule,
    "maximum_normalized_vi_and_fixed_graph_edge_disagreement")
})

test_that("partition comparator drives fixed procurement and retains outputs", {
  spots <- data.frame(
    spot_id = letters[1:8], x = rep(1:4, each = 2), y = rep(1:2, 4),
    value = c(0, 0, 0, 0, 1, 1, 1, 1)
  )
  edges <- data.frame(source = letters[1:7], target = letters[2:8])
  analysis <- function(x) stats::setNames(ifelse(x$value < 0.5, "low", "high"), x$spot_id)
  x <- sparq_assess_procurement(
    data = spots, analysis_function = analysis, output_type = "partition",
    partition_graph = edges, x_col = "x", y_col = "y", retention = 0.75,
    n_iterations = 2, scenarios = "uniform_random", preflight = FALSE,
    min_iterations = 2, instability_bootstrap_B = 20, verbose = FALSE
  )
  comparisons <- x$assessments$uniform_random$comparisons
  expect_true(all(c("normalized_vi", "edge_disagreement", "instability", "ari") %in% names(comparisons)))
  expect_length(x$assessments$uniform_random$perturbed_results, 2L)
})
