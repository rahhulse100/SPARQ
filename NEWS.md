# SPARQ news

## Development

- Network instability is now the weighted-Jaccard (Ruzicka) distance over
  every edge of both networks. Edges of a lost node count with perturbed
  weight 0, so node loss costs the edge weight that node carried; this replaces
  the maximum of common-node edge disagreement and node-coverage disagreement.
  Without node loss the score is unchanged. Common-node components remain in
  the output, and `full_weighted_disagreement` is added.
- A reference network with no nonzero edges is now unassessable. The
  comparator errors, and assessments stop before running perturbations, instead
  of reporting instability 0.
- Standardized network results now retain self-loops so autocrine and
  within-group communication can be assessed without dropping native edges.

- Adaptive assessment now defaults to cutoff-free Monte Carlo precision
  stopping for median comparator instability. Planned batch looks use
  Bonferroni-corrected nonparametric order-statistic intervals, so stopping
  controls numerical precision without assigning reliable/unreliable labels.
  Calibrated-support and reliability-certificate stopping remain available
  only when explicitly requested with their corresponding thresholds.
- Added a declared signed, weighted, directed, multilayer network-result
  contract and a sign-aware weighted-Jaccard comparator. Binary unit-weight
  graphs reduce to the previous edge-Jaccard distance.
- Replaced the spatial-partition ARI/boundary-F1/domain-adjacency weighted
  comparator with two direct, method-agnostic components: normalized variation
  of information and fixed-graph edge disagreement. Authoritative instability
  is their maximum; ARI remains diagnostic. Partition weights were removed.
- Complete perturbed outputs are retained by default across core, workflow,
  adaptive, and multi-analysis interfaces.
- Spatial-partition assessment now defines `partition_graph` as a fixed
  tissue-geometry evaluation graph created independently of the domain method
  before perturbation. Assessments record this role alongside the existing
  graph fingerprint. The scoring equation is unchanged.
- Added `sparq_ranked_result()` as an explicit adapter for method-specific
  ranking tables and named score vectors. The ranked comparator now rejects
  ambiguous containers and rankings shorter than the declared `top_k`, and
  records candidate-universe diagnostics without changing top-k Jaccard
  instability.

## 0.2.0 — 2026-10-04

- Spatial-domain partition assessments require a declared fixed
  tissue-geometry evaluation graph and use a three-part agreement by default:
  global ARI, one-hop-tolerant boundary F1, and matched domain-adjacency
  Jaccard. The default instability is one minus their equally weighted mean.
  This applies to workflow, fixed procurement, adaptive procurement, and
  multi-analysis partition assessments. The graph is defined independently of
  the domain method before perturbation; no graph is created silently.
- `sparq_partition_analysis()` records the fixed evaluation graph, the weighted
  spatial agreement threshold, and any predeclared component weights.

- Added `sparq_assess_many()` and `sparq_report_many()` for paired evaluation
  of several user-defined analyses on one shared reference input and identical
  retained-spot sets. The report bundle writes a cross-analysis summary,
  failure ledger, manifest, and one complete audit directory per analysis.
- Added package tests for shared retained-spot sets, multi-analysis audit
  bundles, and agreement of adaptive and fixed assessments in a deterministic
  full-retention case.

- Added a runnable procurement-aware vignette using a simulated spatial
  section, so the complete workflow can be evaluated without access to a
  laboratory-owned spatial dataset.
- Added `sparq_assess_procurement()` and `sparq_report_procurement()` for one
  shared-reference assessment across explicit uniform, local-hole, edge, and
  quality-weighted support-loss scenarios. The workflow records scenario-level
  support, loss audits, quality summaries, and per-scenario report bundles;
  it explicitly does not perform batch correction or imputation.
- Reports now write a reproducibility manifest, loaded-package versions,
  session information, settings, input data/row-ID fingerprints, and direct
  input row identifiers when an output directory is supplied.

- Added workflow, script, spatial-object, and adaptive assessment interfaces.
- Added `quick`, `standard`, and `thorough` presets.
- Added conventional assessment `summary()`, `plot()`, and `as.data.frame()` methods.
- Added a cohort workflow runner with aggregate progress, failure handling, and audit manifest export.
- Added R help pages, a citation record, continuous package checks, and an updated project README.
- Added direct tolerance-based reliability certificates and an anytime-valid
  beta-binomial mixture confidence sequence for adaptive stopping.
- Added explicit quality-weighted, edge-weighted, contiguous, uniform, and
  custom spatial loss mechanisms with retained-spot audit tables.
- Added discrete reliability-frontier estimation and empirical-Bayes
  beta-binomial cohort reliability inference.

## 0.0.3.9000

- Development version used for the initial support-quality, known-truth benchmark,
  reliability, and ablation implementations.
