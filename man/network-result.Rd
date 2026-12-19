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
\code{instability} (also \code{full_weighted_disagreement}) and the
common-node topology, weight, sign, magnitude, composition, node-coverage, and
edge-count components.
}
\description{
Declares a method-independent network output contract and compares a
reference network with a perturbed network. Self-loops are ordinary edges.
}
\details{
Each signed edge weight \eqn{w_e} is split into nonnegative channels
\eqn{w_e^+=\max(w_e,0)} and \eqn{w_e^-=\max(-w_e,0)}. If \eqn{x} and \eqn{y}
are the channel vectors over every nonzero edge of both networks, network
instability is the Ruzicka (weighted Jaccard) distance

\deqn{I = 1 - \frac{\sum_j \min(x_j,y_j)}{\sum_j \max(x_j,y_j)}.}

An edge whose endpoint was lost in the perturbed run has perturbed weight
zero, so node loss costs the share of edge weight that node carried. Without
node loss, \eqn{I} equals weighted-Jaccard disagreement on commonly evaluable
nodes, which is also reported as \code{edge_weighted_disagreement}. \eqn{I}
is bounded by zero and one and reduces to edge-Jaccard distance for binary
unit-weight networks. A nonempty reference compared with an empty perturbed
network has \eqn{I = 1}. A reference network with no nonzero edges is
unassessable: the comparator stops with an error, and assessment functions stop
before running perturbations.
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
