\name{sparq_ranked_result}
\alias{sparq_ranked_result}
\title{Standardize a method's ranked-feature output}
\usage{
sparq_ranked_result(x, feature_col = NULL, score_col = NULL,
  decreasing = TRUE)
}
\arguments{
  \item{x}{An ordered atomic feature vector, a named numeric score vector, or
  a data frame containing feature IDs and optionally scores.}
  \item{feature_col}{For a data frame, the name of the feature-ID column.}
  \item{score_col}{Optional name of a finite numeric score column. When absent,
  input row order is retained.}
  \item{decreasing}{Whether larger scores rank first.}
}
\value{An ordered character vector of unique feature IDs.}
\description{
Converts common method outputs into SPARQ's method-agnostic ranked-result
contract. Data-frame columns are always selected explicitly. Named numeric
score vectors are ordered by score with feature IDs taken from their names.
Score ties are broken by feature ID so repeated runs are deterministic.
}
