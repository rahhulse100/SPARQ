<table>
  <tr>
    <td width="150" valign="middle">
      <img src="docs/assets/sparq-hero.png" width="130" alt="SPARQ spatial-transcriptomics perturbation illustration">
    </td>
    <td valign="middle">
      <h1>SPARQ</h1>
      <strong>Spatial Perturbation Analysis for Reliability Quantification</strong>
    </td>
  </tr>
</table>

[![R-CMD-check](https://github.com/rahhulse100/SPARQ/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/rahhulse100/SPARQ/actions/workflows/R-CMD-check.yaml)
[![R version](https://img.shields.io/badge/R-%3E%3D%204.1-276DC3)](https://www.r-project.org/)

SPARQ repeatedly reruns a spatial-transcriptomic analysis after controlled spot
loss and measures how much its result changes. The primary output is continuous:
the distribution of output-specific instability values and its uncertainty under
the declared loss model. SPARQ does not denoise data, impute missing tissue,
replace the analysis method, or establish biological truth.

SPARQ supports four built-in output types:

- **scalar**: one numeric estimate, score, or statistic;
- **ranked**: an ordered gene, feature, pathway, or interaction list;
- **partition**: spot-level domain or cluster labels;
- **graph**: binary graphs or declared signed, weighted, directed, multilayer
  networks, including self-loops.

For perturbation \(b\), SPARQ computes

\[
I_b = C(y_0, y_b),
\]

where \(y_0\) is the reference result, \(y_b\) is the rerun result, and \(C\)
is the comparator for that output class. Adaptive assessment estimates the
median of the \(I_b\) values and, by default, stops only when its sequentially
corrected interval reaches a requested numerical precision. No universal
reliable/unreliable cutoff is inferred. A study may optionally add a
prespecified tolerance or a separately calibrated decision rule.

## Check workflow compatibility before the full run

Before launching an expensive assessment, use one reference run plus one small,
deterministic spot-removal run to verify that the analysis survives missing
spots. The preflight checks input size, coordinate columns, output type, and,
for partitions, exact alignment between returned and retained spot IDs.
This is a workflow compatibility check; it does not validate a scientific
parameter choice, package provenance, or biological interpretation.

```r
sparq_validate_workflow(
  data = spot_data,
  analysis_function = function(data) mean(data$signature_score),
  output_type = "scalar"
)
```

## Installation

Install the development package from GitHub:

```r
install.packages("remotes")
remotes::install_github("rahhulse100/SPARQ")
library(SPARQ)
```

For a fully runnable five-minute example using a simulated spatial section,
open the procurement-aware tutorial after installation:

```r
vignette("procurement-workflow", package = "SPARQ")
```

## Standard workflow

Give SPARQ a spot-level data frame and a function that reruns the analysis after rows have been removed. For a scalar result:

```r
set.seed(1)
spot_data <- data.frame(
  signature_score = rnorm(100),
  x = runif(100),
  y = runif(100)
)

assessment <- sparq_assess_workflow(
  data = spot_data,
  analysis_function = function(data) mean(data$signature_score),
  output_type = "scalar",
  stress_model = "uniform_random",
  retention = 0.75,
  n_iterations = 100,
  result_id = "section_001",
  reference_scale = 1,
  seed = 1
)

assessment$summary
assessment$comparisons
```

## Presets and familiar result methods

Start with a named protocol instead of choosing every setting. SPARQ prints the
resolved settings at the start of an assessment and records them in the output.
Explicit arguments always override one preset value.

```r
assessment <- sparq_assess_workflow(
  data = spot_data,
  analysis_function = function(data) mean(data$signature_score),
  output_type = "scalar",
  preset = "standard"
)

summary(assessment)
as.data.frame(assessment)
plot(assessment)
```

| Preset | Perturbations | Minimum completed | Instability bootstrap draws |
| --- | ---: | ---: | ---: |
| `quick` | 25 | 15 | 200 |
| `standard` | 100 | 50 | 2,000 |
| `thorough` | 500 | 100 | 10,000 |

All presets retain 75% of observations by default. Use `sparq_preset()` to
inspect the complete setting list, or override any setting directly.

## Optional tolerance-based reliability decisions

SPARQ does not require a cutoff to estimate instability. When a study has an
externally justified tolerance, SPARQ can additionally make a three-way
decision from the observed perturbations. The analyst must prespecify the
largest acceptable change and the required preservation probability. The
decision is `supported`, `not_supported`, or `inconclusive`; failed reruns count
conservatively as not preserving the result.

```r
assessment <- sparq_assess_workflow(
  data = spot_data,
  analysis_function = function(data) mean(data$signature_score),
  output_type = "scalar",
  reliability_tolerance = 0.10,
  required_reliability = 0.90
)

assessment$reliability_decision
```

## Output contracts and method adapters

SPARQ compares each result in its native output space.  Use an analysis
specification when an assessment needs both a comparator and an explicit
preservation rule. These constructors are for tolerance-based certificates;
the cutoff-free workflow interfaces accept the same output classes without
requiring a biological tolerance. SPARQ never assigns one silently.

```r
domain_analysis <- sparq_partition_analysis(
  analysis_function = run_domains,
  spatial_graph = fixed_tissue_geometry_edges,
  max_instability = domain_tolerance
)

gene_analysis <- sparq_ranked_analysis(
  analysis_function = function(x) {
    result <- run_gene_ranking(x)
    sparq_ranked_result(result, feature_col = "gene", score_col = "statistic")
  },
  top_k = 100,
  min_jaccard = 0.60
)

neighborhood_analysis <- sparq_graph_analysis(
  analysis_function = run_neighborhood_graph,
  min_edge_jaccard = 0.60
)

pathway_analysis <- sparq_scalar_analysis(
  analysis_function = run_pathway_score,
  max_normalized_change = 0.20,
  reference_scale = 1
)
```

The four built-in result classes are:

| Result class | Examples | Primary instability | Optional certificate |
| --- | --- | --- | --- |
| `partition` | spatial domains, clusters, cell labels | `max(normalized VI, fixed-graph edge disagreement)` | maximum accepted structural instability |
| `ranked` | genes, pathways, ligand--receptor pairs | `1 - top-k Jaccard` | minimum accepted top-*k* Jaccard |
| `graph` | binary or signed, weighted, directed, multilayer networks | sign-aware weighted-Jaccard disagreement on commonly evaluable nodes | minimum accepted weighted edge Jaccard |
| `scalar` | activity, abundance, effect size | absolute change, interpreted against a declared scale | maximum accepted normalized change |

“Method-agnostic” refers to these result contracts, not to silently guessing a
method's inputs or output columns. The researcher supplies a rerun function or
adapter for BANKSY, CellChat, SPARK-X, or another method; SPARQ then applies the
same declared comparator to every valid output of that class.

Ranked methods may return different table and score formats, but SPARQ's
comparator receives one common object: at least `top_k` ordered, unique,
nonempty feature IDs. `sparq_ranked_result()` converts an explicitly selected
method table or named score vector into that contract and resolves score ties
deterministically by feature ID. SPARQ does not infer which table column is the
gene identifier or which direction of a method-specific statistic is better.

For a result outside these classes, use `sparq_custom_analysis()` and supply a
comparator that returns a non-negative `instability` column.

### Spatial domain partitions

For a spatial-domain method such as BANKSY, SPARQ measures global partition
change with normalized variation of information and local spatial change with
fixed-graph edge disagreement. The authoritative instability is the maximum
of the two components, so a severe global or local failure cannot be hidden by
the other value. ARI is retained only as a diagnostic. A fixed tissue-geometry
evaluation graph is required. Define it once from the complete tissue geometry,
independently of the domain method, before perturbation; SPARQ induces that same
graph onto retained spots and never rebuilds it from a perturbed result.

```r
# Two columns of spot IDs defining the fixed tissue-geometry evaluation graph.
# This graph is independent of BANKSY and is shared by every domain method.
tissue_edges <- fixed_tissue_geometry_edges

assessment <- sparq_assess_procurement_adaptive(
  data = spot_data,
  analysis_function = run_banksy_domains,
  output_type = "partition",
  partition_graph = tissue_edges,
  x_col = "x", y_col = "y", quality_col = "library_size",
  stopping_mode = "precision",
  target_half_width = 0.05,
  min_iterations = 30,
  batch_size = 10,
  max_iterations = 500
)
```

This default reports continuous instability and a sequentially corrected
uncertainty interval; it does not label the result reliable or unreliable. A
tolerance remains available as an explicit study choice, but SPARQ does not
infer one from pathology or a held-out clean result. The comparator does not
reconstruct missing spots or alter BANKSY labels.

### Neighborhood and communication networks

For neighborhood, ligand--receptor, and cell--cell communication analyses,
declare the nodes that were evaluable in each run together with edge weights,
layers, and directionality. Raw edge tables are intentionally rejected because
their semantics are ambiguous.

```r
network_result <- sparq_network_result(
  edges = communication_edges,
  nodes = evaluable_cell_groups,
  source_col = "source",
  target_col = "target",
  weight_col = "probability",
  layer_cols = "pathway",
  directed = TRUE
)
```

The network comparator first induces both results onto their commonly
evaluable nodes. It then splits signed weights into positive and negative
channels and reports weighted-Jaccard disagreement as the primary instability.
Topology, magnitude, composition, sign, node coverage, and edge-count
components are retained separately. Two empty comparable networks have zero
instability, while empty-versus-nonempty has instability one; no sentinel edge
is required. Loss of a reference node contributes through one minus reference
node coverage, and the primary instability is the maximum of that component
and weighted-edge disagreement. Binary unit-weight networks reduce exactly to ordinary
edge-Jaccard disagreement. Self-loops are retained, allowing autocrine and
within-group communication to be assessed.

The assessment functions remain separate by design.  `sparq_assess_many()` is
for several analyses on the same retained-spot sets;
`sparq_assess_procurement()` is for one analysis across declared support-loss
models; and `sparq_assess_adaptive()` is for one expensive analysis with
sequential stopping.  A study-level script can call them separately and retain
per-analysis failure logs rather than concealing one failed method inside a
large combined call.

SPARQ prints a compact execution log by default: the reference analysis,
perturbation progress, completed and failed reruns, median instability, and the
descriptive support summary. A support-quality label is not a reliability
certificate. A certificate is produced only when the analyst explicitly
supplies its tolerance and probability requirement. Set `verbose = FALSE` for
notebooks, batch jobs, or programmatic runs where console output is not wanted.

```r
assessment

# <SPARQ workflow assessment: section_001>
#   Output type: scalar
#   Support quality: 0.91 (adequate support)
#   Completed perturbations: 100/100; failed: 0
#   Median instability: 0.04; reproducibility: 0.96
```

For domain analysis, the supplied analysis function must return a named vector
of spot IDs and domain labels. A ranked analysis returns an ordered unique
feature vector. A graph analysis can return a canonical binary edge-ID vector
for compatibility or a `sparq_network_result()` that explicitly declares node,
weight, layer, and direction semantics. The standardized network contract is
required when edge weights, signed effects, layers, or changing evaluable-node
sets matter.

## Reusing an existing R script

`sparq_assess_script()` allows a user to reuse a script rather than writing an R function. SPARQ injects the current perturbed data under `input_object`; the script must create `result_object`.

```r
assessment <- sparq_assess_script(
  data = spot_data,
  script = "banksy_analysis.R",
  input_object = "seurat_obj",
  result_object = "banksy_domains",
  output_type = "partition",
  partition_graph = fixed_tissue_geometry_edges,
  retention = 0.75,
  n_iterations = 100
)
```

The script must use the injected object rather than repeatedly reading an unchanged input file.

## Spatial-object adapters

`sparq_assess_spatial()` accepts a Seurat object, SpatialExperiment object,
Giotto object, or a coordinate-bearing data frame. SPARQ retains the original
object and subsets it for every perturbation, so the supplied analysis function
receives the object type it already expects.

```r
assessment <- sparq_assess_spatial(
  object = seurat_spatial_object,
  analysis_function = function(x) {
    # Rerun BANKSY or another domain method on x.
    # Return named spot labels, e.g. setNames(new_domains, colnames(x)).
  },
  output_type = "partition",
  partition_graph = fixed_tissue_geometry_edges,
  retention = 0.75,
  n_iterations = 100
)
```

For custom spatial classes, provide an adapter with an `extract()` function
that returns spot IDs and named coordinates, plus a `subset()` function that
returns the object restricted to retained spot IDs. See
`?sparq_prepare_spatial` for the exact contract.

## Cutoff-free adaptive precision

For expensive analyses, `sparq_assess_adaptive()` evaluates perturbations in
batches. Its default `precision` mode stops when the simultaneous interval for
median instability reaches the requested half-width, or reports that the
maximum iteration limit was reached. It does not turn precision into a
reliable/unreliable judgment.

```r
adaptive_assessment <- sparq_assess_adaptive(
  data = spot_data,
  analysis_function = function(data) mean(data$signature_score),
  comparator = sparq_compare_scalar,
  retention = 0.75,
  stopping_mode = "precision",
  target_half_width = 0.05,
  batch_size = 10,
  min_iterations = 30,
  max_iterations = 500
)

adaptive_assessment$adaptive_history
adaptive_assessment$adaptive_decision
```

Precision stopping is cutoff-free: it stops when the simultaneous interval
around median instability reaches the requested numerical resolution. For an
explicit tolerance-based decision, set
`stopping_mode = "reliability_certificate"` and supply
`reliability_tolerance`; for a calibrated support cutoff, set
`stopping_mode = "calibrated_support"` and supply `support_threshold`.

### Sequential uncertainty control

Precision mode uses Bonferroni-corrected nonparametric order-statistic
intervals across the planned batch looks. Reliability-certificate mode uses an
anytime-valid beta-binomial mixture confidence sequence for the prespecified
preservation probability. Calibrated-support mode uses corrected bootstrap
intervals across its planned looks. These modes answer different questions and
their thresholds are never substituted for one another.

## Spatial loss mechanisms

Every SPARQ claim is conditional on a stated loss mechanism. In addition to
uniform loss and a contiguous spatial hole, define quality-weighted or
edge-weighted loss explicitly. The retained spot set and its per-spot weights
are audited for every application.

```r
quality_loss <- sparq_define_loss_model(
  type = "quality_weighted",
  quality_col = "library_size",
  quality_direction = "higher_quality_retained",
  quality_strength = 1
)

assessment <- sparq_assess_workflow(
  data = spot_data,
  analysis_function = function(data) mean(data$signature_score),
  output_type = "scalar",
  loss_model = quality_loss,
  reliability_tolerance = 0.10,
  required_reliability = 0.90
)
```

`edge_weighted` loss requires coordinates and preferentially removes spots
farther from the coordinate-wise tissue center. These are specified stress
distributions, not assertions that one mechanism is the true missingness model.

## Procurement-aware sensitivity analysis

When a specimen cannot be recollected, the relevant question is not whether
SPARQ can reconstruct tissue that was never captured. It cannot. Instead,
`sparq_assess_procurement()` runs one shared reference analysis and evaluates
the same conclusion under every declared, data-supported loss scenario:
uniform loss, a contiguous missing region, edge-biased loss, and loss weighted
by a user-supplied spot-level quality metric. The output names the scenario
under which a conclusion becomes fragile and preserves every loss audit.

```r
spot_data$library_size <- rpois(nrow(spot_data), lambda = 1500) + 1L

procurement <- sparq_assess_procurement(
  data = spot_data,
  analysis_function = function(data) mean(data$signature_score),
  output_type = "scalar",
  x_col = "x",
  y_col = "y",
  quality_col = "library_size",
  reliability_tolerance = 0.10,
  required_reliability = 0.90
)

summary(procurement)
plot(procurement)

sparq_report_procurement(
  procurement,
  output_dir = "sparq_procurement_report"
)
```

This is a sensitivity analysis, not batch correction, denoising, imputation,
or a claim that any single loss model is the true procurement process. Batch
correction, when appropriate, is an upstream analysis choice; SPARQ can assess
the stability of its downstream result.

## Reliability frontiers

One retention value answers whether a conclusion survives one sampling regime.
A frontier answers how much sampling can be lost before the conclusion is no
longer certified on a prespecified grid. SPARQ reports the lowest *evaluated*
retention that remains supported at every higher evaluated retention; it never
interpolates a critical value between grid points.

```r
frontier <- sparq_assess_frontier(
  data = spot_data,
  analysis_function = function(data) mean(data$signature_score),
  output_type = "scalar",
  retentions = c(0.50, 0.60, 0.75, 0.90, 1.00),
  reliability_tolerance = 0.10,
  required_reliability = 0.90
)

frontier$frontier
frontier$critical_retention
plot(frontier)
```

## Cohort analyses

For many independent sections, use `sparq_assess_cohort_workflow()` rather than
printing every perturbation from every section. It reports aggregate completion
progress and an estimated remaining time. With `output_dir`, it exports one
manifest containing section IDs, status, failures, elapsed time, seeds, and
support summaries, plus the cohort settings.

```r
cohort <- sparq_assess_cohort_workflow(
  sample_data = sections,
  analysis_function = run_analysis,
  output_type = "partition",
  partition_graph = fixed_tissue_geometry_edges,
  preset = "standard",
  output_dir = "sparq_cohort_output"
)

cohort$manifest
cohort$failures
```

When every section uses the same tolerance and reliability requirement, cohort
assessment also returns `cohort$reliability`. It uses an empirical-Bayes
beta-binomial model to distinguish finite perturbation uncertainty within each
section from reliability variation between sections. It does not treat spots as
biological replicates.

```r
cohort$reliability$section_reliability
cohort$reliability$cohort_summary
```

## Multiple analyses on the same support loss

When a researcher wants to assess several conclusions from one section, use
`sparq_assess_many()`. It runs each analysis on the identical retained-spot
set at each iteration, so differences between analyses cannot be attributed to
different random spot removals. Every analysis retains its own output-specific
comparator and support summary.

```r
many <- sparq_assess_many(
  data = spot_data,
  analyses = list(
    mean_signature = list(
      analysis_function = function(x) mean(x$signature_score),
      output_type = "scalar"
    ),
    ranked_signature = list(
      analysis_function = function(x) names(sort(x$signature_score, decreasing = TRUE)),
      output_type = "ranked", top_k = 25
    )
  ),
  retention = 0.75,
  n_iterations = 100,
  x_col = "x",
  y_col = "y",
  seed = 1
)

summary(many)
sparq_report_many(many, "sparq_multi_analysis_report")
```

For computationally expensive analyses, establish agreement with a fixed
protocol on a prespecified validation subset, then use
`sparq_assess_adaptive()` with a fixed minimum, maximum, confidence level, and
precision target. If a decision rule is used, prespecify it separately.
Adaptive stopping is a compute-saving procedure; it does not alter the
declared retention or support-loss mechanism.

## Reports and audit bundles

`sparq_report()` returns an inspectable report object. With an `output_dir`, it
writes a self-contained audit bundle: the support summary, perturbation table,
failure ledger, settings, reference result, retained perturbation results,
fragility tables, and a PDF overview. Complete perturbation outputs are
retained by default by the core, workflow, adaptive, procurement, and
multi-analysis interfaces. The report also writes a reproducibility manifest
with the SPARQ version and Git commit when available, R/platform/package
versions, timestamp, random settings, input dimensions, input data and row-ID
fingerprints, and the original row IDs for direct spot-level inputs. SPARQ
never creates an output directory unless one is explicitly supplied.

```r
report <- sparq_report(
  assessment,
  output_dir = "sparq_section_001_report"
)

report
report$output_files
```

## Precomputed outputs

If reference and perturbed outputs have already been generated elsewhere, use `sparq_assess_precomputed()` or `sparq_assess_precomputed_files()`. A single baseline output alone cannot be assessed for perturbation robustness.

## Interpretation

SPARQ returns the continuous instability distribution, its summary and
uncertainty, failed-iteration records, loss audits, and—because perturbed
outputs are retained by default—inputs for fragility localization. Instability
is output-class specific: values should be interpreted with the comparator,
retention, loss model, and output settings that produced them. SPARQ does not
claim that one numerical cutoff is universal across biological applications or
result classes.

| SPARQ finding | Valid interpretation | Not a valid interpretation |
| --- | --- | --- |
| Low instability | The output changed little under the declared perturbations. | The result is biologically true. |
| High instability | The output was sensitive to the declared support loss. | SPARQ corrected or disproved the result. |
| Wide precision interval | The requested numerical precision was not reached within the configured run. | The result is false. |
| Explicit certificate | The prespecified tolerance was or was not supported at its stated probability and confidence. | The tolerance was learned automatically or is universal. |
| Quality-weighted fragility | Quality-linked loss could affect the conclusion. | This proves a batch effect. |

Calibration is downstream of assessment. Researchers may use external
known-truth data or application-specific consequences to map continuous
instability to an action, but calibration does not change the measured
perturbation distribution.

## Current package scope

SPARQ is an installable R source package with fixed and adaptive assessments,
four built-in loss models, output-specific comparators, spatial-object and
script adapters, shared-perturbation multi-analysis runs, procurement-scenario
assessment, retention frontiers, cohort summaries, precomputed-output
assessment, and reproducibility reports. Method-specific software remains
external: SPARQ reruns the function supplied by the researcher and evaluates
the returned result contract.
