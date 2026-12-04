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

test_that("unevaluable endpoints contribute through explicit node coverage", {
  reference <- sparq_network_result(
    data.frame(source = c("a", "a", "b"), target = c("b", "c", "c")),
    nodes = c("a", "b", "c"), directed = FALSE
  )
  perturbed <- sparq_network_result(
    data.frame(source = "b", target = "a"),
    nodes = c("a", "b"), directed = FALSE
  )
  observed <- sparq_compare_network(reference, perturbed)
  expect_equal(observed$edge_weighted_disagreement, 0)
  expect_equal(observed$instability, 1 / 3)
  expect_equal(observed$reference_node_coverage, 2 / 3)
  expect_equal(observed$node_coverage_disagreement, 1 / 3)
  expect_equal(observed$n_reference_evaluable_edges, 1)
  expect_equal(observed$n_perturbed_evaluable_edges, 1)
})

test_that("loss of a CellChat-style evaluable group contributes to instability", {
  reference <- sparq_network_result(
    data.frame(
      source = character(), target = character(), weight = numeric(),
      pathway = character()
    ),
    nodes = c("connective", "tumour"), weight_col = "weight",
    layer_cols = "pathway", directed = TRUE
  )
  perturbed <- sparq_network_result(
    data.frame(
      source = character(), target = character(), weight = numeric(),
      pathway = character()
    ),
    nodes = "tumour", weight_col = "weight", layer_cols = "pathway",
    directed = TRUE
  )

  observed <- sparq_compare_network(reference, perturbed)
  expect_equal(observed$edge_weighted_disagreement, 0)
  expect_equal(observed$reference_node_coverage, 0.5)
  expect_equal(observed$node_coverage_disagreement, 0.5)
  expect_equal(observed$instability, 0.5)
  expect_equal(observed$n_common_evaluable_nodes, 1)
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

test_that("network comparator handles valid empty networks without sentinel edges", {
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

  unchanged <- sparq_compare_network(empty, empty)
  expect_equal(unchanged$instability, 0)
  expect_equal(unchanged$edge_weighted_jaccard, 1)
  expect_equal(unchanged$edge_jaccard, 1)
  expect_equal(unchanged$edge_magnitude_disagreement, 0)
  expect_equal(unchanged$edge_composition_disagreement, 0)
  expect_equal(unchanged$n_edge_union, 0)

  gained <- sparq_compare_network(empty, nonempty)
  expect_equal(gained$instability, 1)
  expect_equal(gained$edge_weighted_jaccard, 0)
  expect_equal(gained$edge_jaccard, 0)
  expect_equal(gained$edge_magnitude_disagreement, 1)
  expect_equal(gained$edge_composition_disagreement, 1)
  expect_equal(gained$n_edge_union, 1)

  lost <- sparq_compare_network(nonempty, empty)
  expect_equal(lost$instability, 1)
  expect_equal(lost$n_reference_evaluable_edges, 1)
  expect_equal(lost$n_perturbed_evaluable_edges, 0)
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
  expect_true(all(c("edge_weighted_disagreement",
    "reference_node_coverage", "instability") %in% names(fit$comparisons)))
  localized <- sparq_localize_fragility(
    fit$full_result, fit$perturbed_results, output_type = "graph"
  )
  expect_identical(localized$network_contract,
    "signed_weighted_directed_multilayer")
  expect_true(all(c("n_evaluable", "mean_perturbed_weight") %in%
    names(localized$edges)))
})
