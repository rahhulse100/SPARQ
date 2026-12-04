\name{sparq_network_result}
\alias{sparq_network_result}
\alias{sparq_compare_network}
\title{Declare and compare standardized network results}
\usage{
sparq_network_result(edges, nodes, source_col = "source",
  target_col = "target", weight_col = NULL, layer_cols = NULL,
  directed = TRUE)

sparq_compare_network(full_network, perturbed_network)
}
\arguments{
  \item{edges}{A data frame containing one row per unique network edge.
  Self-loops are supported.}
  \item{nodes}{Unique identifiers for every node whose incident edges were
  evaluable in this analysis run, including isolated nodes.}
  \item{source_col,target_col}{Columns containing source and target node IDs.}
  \item{weight_col}{Optional finite numeric edge-weight column. If omitted,
  every edge receives unit weight. Negative weights are supported.}
  \item{layer_cols}{Optional columns that jointly identify an interaction
  layer, such as ligand--receptor identity or interaction family.}
  \item{directed}{Whether source--target order defines distinct edges.}
  \item{full_network,perturbed_network}{Network results created by
  \code{sparq_network_result}.}
}
\value{
\code{sparq_network_result} returns a standardized network object.
\code{sparq_compare_network} returns one row containing the primary
\code{instability} and all retained topology, weight, sign, magnitude,
composition, coverage, and support components.
}
\description{
Declares a method-independent network output contract and compares two
compatible outputs without counting unavailable endpoints as network rewiring.
Self-loops are retained as ordinary directed or undirected edges, which allows
autocrine and within-group network signals to be assessed without omission.
}
\details{
The comparator first restricts both networks to nodes that were evaluable in
both runs. Each signed edge weight \eqn{w_e} is split into nonnegative channels
\eqn{w_e^+=\max(w_e,0)} and \eqn{w_e^-=\max(-w_e,0)}. If \eqn{x} and \eqn{y}
are the resulting channel vectors, network instability is the weighted
Jaccard/Ruzicka distance

\deqn{I = 1 - \frac{\sum_j \min(x_j,y_j)}{\sum_j \max(x_j,y_j)}.}

It is bounded by zero and one, equals zero only for identical comparable
weighted networks, reaches one for disjoint support or a complete sign
reversal, and reduces exactly to ordinary edge-Jaccard distance for binary
unit-weight networks. When both comparable networks contain no nonzero edges,
their similarity is defined as one and their instability as zero. Comparing an
empty network with a nonempty network yields edge disagreement one. Loss of a
reference node is retained separately from edge rewiring as
eqn{1 - C}, where eqn{C} is reference-node coverage. The reported network
instability is the maximum of weighted-edge disagreement and reference-node
coverage disagreement. Empty networks require no fabricated sentinel edge.
}
\examples{
reference <- sparq_network_result(
  data.frame(source = c("A", "B"), target = c("B", "C"),
    strength = c(1, 0.5)),
  nodes = c("A", "B", "C"), weight_col = "strength", directed = TRUE
)
perturbed <- sparq_network_result(
  data.frame(source = "A", target = "B", strength = 0.8),
  nodes = c("A", "B"), weight_col = "strength", directed = TRUE
)
sparq_compare_network(reference, perturbed)
}
