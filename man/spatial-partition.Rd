\name{sparq_compare_spatial_partition}
\alias{sparq_compare_spatial_partition}
\alias{sparq_compare_partition}
\title{Compare spatial partitions by global and local structural disagreement}
\usage{
sparq_compare_spatial_partition(full_labels, perturbed_labels, edges)

sparq_compare_partition(full_labels, perturbed_labels, edges)
}
\arguments{
  \item{full_labels}{Named reference partition labels.}
  \item{perturbed_labels}{Named rerun partition labels.}
  \item{edges}{A two-column fixed full-tissue geometry evaluation graph.
  Define it once from complete tissue coordinates, independently of the
  domain method and before perturbation.}
}
\value{
A one-row data frame containing normalized variation of information,
fixed-graph edge disagreement, authoritative instability, diagnostic ARI,
raw information components, domain counts, and graph audit counts.
}
\description{
Provides SPARQ's method-agnostic comparator for spatial-domain analyses. It
measures global partition change with normalized variation of information and
local spatial change with fixed-graph edge disagreement.
}
\details{
Variation of information is divided by the natural logarithm of the number of
aligned spots. Edge disagreement is the fraction of induced fixed-graph edges
whose same-domain versus different-domain relationship changes. Authoritative
instability is the maximum of these two values. ARI is reported as a diagnostic
and does not control the reliability decision. The fixed graph is induced onto
spot IDs shared by both partitions and is never rebuilt from a rerun result.
}
\examples{
edges <- data.frame(source = c("a", "b", "c"), target = c("b", "c", "d"))
full <- c(a = "A", b = "A", c = "B", d = "B")
rerun <- c(a = "x", b = "x", c = "y", d = "y")
sparq_compare_spatial_partition(full, rerun, edges)
}
