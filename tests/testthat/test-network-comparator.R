test_that("weighted-network comparator reduces exactly to binary edge Jaccard", {
  reference <- sparq_network_result(
    data.frame(source = c("a", "b"), target = c("b", "c")),
    nodes = c("a", "b", "c", "d"), directed = FALSE
  )
  perturbed <- sparq_network_result(
    data.frame(source = c("b", "c"), target = c("a", "d")),
    nodes = c("a", "b", "c", "d"), directed = FALSE
  )
  observed <- sparq_compare_network(reference, perturbed)
  legacy <- sparq_compare_graph(c("a--b", "b--c"), c("a--b", "c--d"))
  expect_equal(observed$edge_jaccard, 1 / 3)
  expect_equal(observed$edge_weighted_jaccard, 1 / 3)
  expect_equal(observed$instability, 2 / 3)
  expect_equal(observed$instability, legacy$instability)
})

test_that("lost nodes count through the edge mass they carried", {
  reference <- sparq_network_result(
    data.frame(source = c("a", "a", "b"), target = c("b", "c", "c")),
    nodes = c("a", "b", "c"), directed = FALSE
  )
  perturbed <- sparq_network_result(
    data.frame(source = "b", target = "a"),
    nodes = c("a", "b"), directed = FALSE
  )
  observed <- sparq_compare_network(reference, perturbed)
  expect_equal(observed$instability, 2 / 3)
  expect_equal(observed$full_weighted_disagreement, 2 / 3)
  expect_equal(observed$edge_weighted_disagreement, 0)
  expect_equal(observed$reference_node_coverage, 2 / 3)
  expect_equal(observed$node_coverage_disagreement, 1 / 3)
  expect_equal(observed$n_reference_edges, 3)
  expect_equal(observed$n_perturbed_edges, 1)
  expect_equal(observed$n_reference_evaluable_edges, 1)
})

test_that("a lost low-weight group costs its share of communication, not 1/k", {
  reference <- sparq_network_result(
    data.frame(source = c("a", "a"), target = c("b", "c"), weight = c(9, 1)),
    nodes = c("a", "b", "c"), weight_col = "weight", directed = TRUE
  )
  perturbed <- sparq_network_result(
    data.frame(source = "a", target = "b", weight = 9),
    nodes = c("a", "b"), weight_col = "weight", directed = TRUE
  )
  observed <- sparq_compare_network(reference, perturbed)
  expect_equal(observed$instability, 0.1)
  expect_equal(observed$node_coverage_disagreement, 1 / 3)
})

test_that("without node loss the score equals common-node weighted Jaccard", {
  set.seed(4)
  reference <- sparq_network_result(
    data.frame(source = c("a", "a", "b", "c"), target = c("b", "c", "c", "a"),
      weight = c(0.4, -0.2, 0.7, 0.1)),
    nodes = c("a", "b", "c"), weight_col = "weight", directed = TRUE
  )
  perturbed <- sparq_network_result(
    data.frame(source = c("a", "b", "c"), target = c("b", "c", "b"),
      weight = c(0.3, 0.9, 0.05)),
    nodes = c("a", "b", "c"), weight_col = "weight", directed = TRUE
  )
  observed <- sparq_compare_network(reference, perturbed)
  expect_equal(observed$instability, observed$edge_weighted_disagreement)
  expect_true(observed$instability > 0 && observed$instability < 1)
})

test_that("an empty reference network is unassessable", {
  empty <- sparq_network_result(
    data.frame(source = character(), target = character(), weight = numeric(),
      pathway = character()),
    nodes = c("connective", "tumour"), weight_col = "weight",
    layer_cols = "pathway", directed = TRUE
  )
  expect_error(sparq_compare_network(empty, empty), "unassessable")
})

test_that("network comparator retains weight, sign, direction, and layer changes", {
  make_network <- function(source = "a", target = "b", weight = 1,
      layer = "L1") {
    sparq_network_result(
      data.frame(source = source, target = target, weight = weight,
        layer = layer),
      nodes = c("a", "b"), weight_col = "weight", layer_cols = "layer",
      directed = TRUE
    )
  }
  reference <- make_network()
  expect_equal(sparq_compare_network(reference, make_network(weight = 0.5))$instability, 0.5)
  expect_equal(sparq_compare_network(reference, make_network(weight = -1))$instability, 1)
  expect_equal(sparq_compare_network(reference, make_network(source = "b", target = "a"))$instability, 1)
  expect_equal(sparq_compare_network(reference, make_network(layer = "L2"))$instability, 1)
})

test_that("network comparator retains autocrine self-loop communication", {
  reference <- sparq_network_result(
    data.frame(
      source = c("a", "a"), target = c("a", "b"),
      weight = c(2, 1), pathway = c("P1", "P1")
    ),
    nodes = c("a", "b"), weight_col = "weight",
    layer_cols = "pathway", directed = TRUE
  )
  perturbed <- sparq_network_result(
    data.frame(
      source = c("a", "a"), target = c("a", "b"),
      weight = c(1, 1), pathway = c("P1", "P1")
    ),
    nodes = c("a", "b"), weight_col = "weight",
    layer_cols = "pathway", directed = TRUE
  )

  observed <- sparq_compare_network(reference, perturbed)
  expect_equal(observed$edge_weighted_jaccard, 2 / 3)
  expect_equal(observed$instability, 1 / 3)
  expect_equal(observed$n_reference_evaluable_edges, 2)
  expect_true(any(reference$edges$source == reference$edges$target))
})

test_that("empty networks: perturbed loss scores 1, empty reference fails closed", {
  empty_edges <- data.frame(
    source = character(), target = character(), weight = numeric(),
    pathway = character(), stringsAsFactors = FALSE
  )
  empty <- sparq_network_result(
    empty_edges, nodes = c("a", "b"), weight_col = "weight",
    layer_cols = "pathway", directed = TRUE
  )
  nonempty <- sparq_network_result(
    data.frame(source = "a", target = "b", weight = 2, pathway = "P1"),
    nodes = c("a", "b"), weight_col = "weight",
    layer_cols = "pathway", directed = TRUE
  )

  lost <- sparq_compare_network(nonempty, empty)
  expect_equal(lost$instability, 1)
  expect_equal(lost$n_reference_edges, 1)
  expect_equal(lost$n_perturbed_edges, 0)
  expect_equal(lost$edge_magnitude_disagreement, 1)

  expect_error(sparq_compare_network(empty, nonempty), "unassessable")
  expect_error(sparq_compare_network(empty, empty), "unassessable")
})

test_that("assessment stops before perturbing when the reference network is empty", {
  spots <- data.frame(id = paste0("s", 1:12), x = 1:12, y = 0)
  calls <- 0L
  empty_analysis <- function(x) {
    calls <<- calls + 1L
    sparq_network_result(
      data.frame(source = character(), target = character()),
      nodes = sort(x$id), directed = FALSE
    )
  }
  expect_error(
    sparq_assess_workflow(
      data = spots, analysis_function = empty_analysis,
      output_type = "graph", retention = 0.75, n_iterations = 4,
      min_iterations = 2, instability_bootstrap_B = 10,
      verbose = FALSE, seed = 3
    ),
    "unassessable"
  )
  expect_equal(calls, 1L)
})

test_that("network result contract fails closed on ambiguous inputs", {
  expect_error(
    sparq_network_result(
      data.frame(source = c("a", "a"), target = c("b", "b")),
      nodes = c("a", "b")
    ),
    "Duplicate network edge"
  )
  expect_error(
    sparq_network_result(
      data.frame(source = "a", target = "c"), nodes = c("a", "b")
    ),
    "absent from nodes"
  )
  expect_error(
    sparq_compare_graph(
      sparq_network_result(data.frame(source = "a", target = "b"),
        nodes = c("a", "b")),
      c("a--b")
    ),
    "must both be"
  )
})

test_that("network outputs traverse workflow validation and assessment", {
  spots <- data.frame(
    id = paste0("s", seq_len(20)), value = seq_len(20),
    x = seq_len(20), y = rep(c(0, 1), 10), stringsAsFactors = FALSE
  )
  network_analysis <- function(x) {
    ids <- sort(x$id)
    sparq_network_result(
      data.frame(source = ids[-length(ids)], target = ids[-1L]),
      nodes = ids, directed = FALSE
    )
  }
  checked <- sparq_validate_workflow(
    data = spots, analysis_function = network_analysis,
    output_type = "graph", preflight_retention = 0.75,
    verbose = FALSE, seed = 31
  )
  expect_true(checked$passed)
  fit <- sparq_assess_workflow(
    data = spots, analysis_function = network_analysis,
    output_type = "graph", retention = 0.75, n_iterations = 4,
    min_iterations = 2, instability_bootstrap_B = 10,
    verbose = FALSE, seed = 31, keep_perturbed_results = TRUE
  )
  expect_true(all(c("full_weighted_disagreement", "edge_weighted_disagreement",
    "reference_node_coverage", "instability") %in% names(fit$comparisons)))
  localized <- sparq_localize_fragility(
    fit$full_result, fit$perturbed_results, output_type = "graph"
  )
  expect_identical(localized$network_contract,
    "signed_weighted_directed_multilayer")
  expect_true(all(c("n_evaluable", "mean_perturbed_weight") %in%
    names(localized$edges)))
})
