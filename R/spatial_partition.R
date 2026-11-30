# Method-agnostic comparison of discrete spatial-domain partitions.

.sparq_partition_graph_role <- function() {
  "fixed_tissue_geometry_evaluation_graph"
}

.sparq_partition_instability_rule <- function() {
  "maximum_normalized_vi_and_fixed_graph_edge_disagreement"
}

.sparq_spatial_partition_edges <- function(edges) {
  if (is.matrix(edges)) edges <- as.data.frame(edges, stringsAsFactors = FALSE)
  if (!is.data.frame(edges) || ncol(edges) < 2L || !nrow(edges)) {
    stop("edges must be a nonempty two-column data frame or matrix.", call. = FALSE)
  }
  out <- data.frame(
    source = as.character(edges[[1L]]),
    target = as.character(edges[[2L]]),
    stringsAsFactors = FALSE
  )
  if (anyNA(out) || any(!nzchar(out$source)) || any(!nzchar(out$target))) {
    stop("edges must contain nonmissing, nonempty spot IDs.", call. = FALSE)
  }
  if (any(out$source == out$target)) {
    stop("Self-loop edges are not valid neighborhood edges.", call. = FALSE)
  }
  left <- pmin(out$source, out$target)
  right <- pmax(out$source, out$target)
  out <- unique(data.frame(source = left, target = right, stringsAsFactors = FALSE))
  rbind(out, data.frame(source = out$target, target = out$source, stringsAsFactors = FALSE))
}

.sparq_align_partitions <- function(full_labels, perturbed_labels) {
  a_names <- names(full_labels)
  b_names <- names(perturbed_labels)
  if (is.null(a_names) || is.null(b_names)) {
    stop("Spatial partitions must be named by unique spot IDs.", call. = FALSE)
  }
  if (anyNA(c(a_names, b_names)) || any(!nzchar(c(a_names, b_names))) ||
      anyDuplicated(a_names) || anyDuplicated(b_names)) {
    stop("Partition IDs must be unique, nonmissing, and nonempty.", call. = FALSE)
  }
  ids <- intersect(a_names, b_names)
  full_labels <- full_labels[match(ids, a_names)]
  perturbed_labels <- perturbed_labels[match(ids, b_names)]
  if (length(ids) < 2L || anyNA(full_labels) || anyNA(perturbed_labels) ||
      any(!nzchar(as.character(full_labels))) ||
      any(!nzchar(as.character(perturbed_labels)))) {
    stop("At least two nonmissing, nonempty aligned partition labels are required.", call. = FALSE)
  }
  list(
    ids = as.character(ids),
    full = stats::setNames(as.character(full_labels), as.character(ids)),
    perturbed = stats::setNames(as.character(perturbed_labels), as.character(ids))
  )
}

.sparq_partition_information_components <- function(full_labels, perturbed_labels) {
  contingency <- table(full_labels, perturbed_labels)
  n <- sum(contingency)
  joint <- contingency / n
  full_probability <- rowSums(joint)
  perturbed_probability <- colSums(joint)
  full_entropy <- -sum(full_probability[full_probability > 0] *
    log(full_probability[full_probability > 0]))
  perturbed_entropy <- -sum(perturbed_probability[perturbed_probability > 0] *
    log(perturbed_probability[perturbed_probability > 0]))
  independent <- outer(full_probability, perturbed_probability)
  positive <- joint > 0
  mutual_information <- sum(joint[positive] * log(joint[positive] / independent[positive]))
  variation_of_information <- max(
    0,
    full_entropy + perturbed_entropy - 2 * mutual_information
  )
  normalized_vi <- variation_of_information / log(n)
  list(
    full_entropy = full_entropy,
    perturbed_entropy = perturbed_entropy,
    mutual_information = mutual_information,
    variation_of_information = variation_of_information,
    normalized_vi = min(1, max(0, normalized_vi))
  )
}

.sparq_partition_edge_components <- function(full_labels, perturbed_labels, edges) {
  full_same_domain <- full_labels[edges$source] == full_labels[edges$target]
  perturbed_same_domain <- perturbed_labels[edges$source] == perturbed_labels[edges$target]
  changed <- full_same_domain != perturbed_same_domain
  list(
    edge_disagreement = mean(changed),
    n_changed_edge_relations = sum(changed),
    full_boundary_edge_fraction = mean(!full_same_domain),
    perturbed_boundary_edge_fraction = mean(!perturbed_same_domain)
  )
}

#' Compare spatial partitions by global and local structural disagreement
#'
#' This comparator evaluates the partition returned by any spatial-domain
#' method without using method internals or pathology labels. It aligns the
#' reference and rerun partitions by shared spot ID and induces one fixed
#' full-tissue geometry graph onto those aligned spots.
#'
#' Global change is normalized variation of information (VI divided by the
#' natural logarithm of the number of aligned spots). Local change is the
#' fraction of fixed-graph edges whose same-domain versus different-domain
#' relationship changes. The authoritative `instability` is the maximum of
#' these two values, so severe global or local damage cannot be hidden by a
#' smaller component. ARI is retained as a diagnostic and does not control the
#' decision.
#'
#' @param full_labels Named reference partition labels.
#' @param perturbed_labels Named rerun partition labels.
#' @param edges A two-column fixed full-tissue geometry evaluation graph.
#'   Define it once from complete tissue coordinates, independently of the
#'   domain method and before perturbation. The graph is induced onto shared
#'   retained spots; it is never rebuilt from a rerun result.
#'
#' @return A one-row data frame containing normalized VI, fixed-graph edge
#'   disagreement, their raw supporting components, diagnostic ARI, and
#'   `instability = max(normalized_vi, edge_disagreement)`.
#' @export
sparq_compare_spatial_partition <- function(full_labels, perturbed_labels, edges) {
  aligned <- .sparq_align_partitions(full_labels, perturbed_labels)
  graph <- .sparq_spatial_partition_edges(edges)
  graph_vertices <- unique(c(graph$source, graph$target))
  missing_vertices <- setdiff(aligned$ids, graph_vertices)
  if (length(missing_vertices)) {
    stop(
      "The fixed tissue-geometry evaluation graph lacks aligned spot IDs: ",
      paste(head(missing_vertices, 5L), collapse = ", "),
      call. = FALSE
    )
  }
  graph <- graph[
    graph$source %in% aligned$ids & graph$target %in% aligned$ids,
    , drop = FALSE
  ]
  undirected <- graph[graph$source < graph$target, , drop = FALSE]
  if (!nrow(undirected)) {
    stop("No supplied neighborhood edges remain after partition alignment.", call. = FALSE)
  }

  information <- .sparq_partition_information_components(
    aligned$full, aligned$perturbed
  )
  edge <- .sparq_partition_edge_components(
    aligned$full, aligned$perturbed, undirected
  )
  ari <- .sparq_partition_ari_component(
    aligned$full, aligned$perturbed
  )$ari
  instability <- max(information$normalized_vi, edge$edge_disagreement)

  data.frame(
    normalized_vi = information$normalized_vi,
    edge_disagreement = edge$edge_disagreement,
    instability = instability,
    ari = ari,
    variation_of_information = information$variation_of_information,
    full_entropy = information$full_entropy,
    perturbed_entropy = information$perturbed_entropy,
    mutual_information = information$mutual_information,
    n_aligned = length(aligned$ids),
    n_full_domains = length(unique(aligned$full)),
    n_perturbed_domains = length(unique(aligned$perturbed)),
    n_evaluation_edges = nrow(undirected),
    n_changed_edge_relations = edge$n_changed_edge_relations,
    full_boundary_edge_fraction = edge$full_boundary_edge_fraction,
    perturbed_boundary_edge_fraction = edge$perturbed_boundary_edge_fraction,
    instability_rule = .sparq_partition_instability_rule(),
    stringsAsFactors = FALSE
  )
}

#' Compare spatial-domain partitions in a fixed tissue-geometry space
#'
#' Public alias for [sparq_compare_spatial_partition()].
#'
#' @inheritParams sparq_compare_spatial_partition
#' @return A one-row spatial partition comparison table.
#' @export
sparq_compare_partition <- function(full_labels, perturbed_labels, edges) {
  sparq_compare_spatial_partition(
    full_labels = full_labels,
    perturbed_labels = perturbed_labels,
    edges = edges
  )
}
