#' Assess procurement-aware spatial support sensitivity
#'
#' Evaluates one downstream spatial-transcriptomic result against a declared
#' collection of plausible support-loss scenarios. This workflow is designed to
#' make sensitivity to section coverage, edge loss, local tissue loss, and
#' spot-level quality variation transparent. It does not correct batch effects,
#' impute unobserved tissue, or recover biological information absent from the
#' specimen.
#'
#' The reference analysis is run once and reused for every scenario. Each
#' scenario is otherwise an independent SPARQ assessment with its own
#' perturbation comparisons and loss audit.
#'
#' @param data A nonempty spot-level data frame.
#' @param analysis_function A function rerunning the user's analysis on a
#'   perturbed data frame.
#' @param output_type One of `"scalar"`, `"ranked"`, `"partition"`, or
#'   `"graph"`.
#' @param comparator Optional output comparator. When supplied, it replaces the
#'   default comparator for `output_type`. This enables an explicitly declared
#'   output-specific comparison such as [sparq_compare_spatial_partition()].
#' @param partition_graph Declared fixed tissue-geometry evaluation graph for a
#'   partition assessment. Define it once from the complete tissue geometry,
#'   independently of the domain method, before any perturbations. It is
#'   required even when a custom comparator is supplied so the evaluation
#'   geometry remains auditable.
#' @param x_col,y_col Optional names of finite numeric coordinate columns.
#'   They are required by `"contiguous_hole"` and `"edge_weighted"` scenarios.
#' @param quality_col Optional name of a finite numeric spot-level quality
#'   metric, such as library size or detected-gene count. It is required by the
#'   `"quality_weighted"` scenario.
#' @param scenarios Character vector of scenario names. Allowed names are
#'   `"uniform_random"`, `"contiguous_hole"`, `"edge_weighted"`, and
#'   `"quality_weighted"`. If `NULL`, SPARQ uses every scenario supported by
#'   the supplied columns.
#' @param retention,n_iterations,preset Perturbation settings passed to
#'   [sparq_assess_workflow()].
#' @param quality_direction Whether higher or lower values of `quality_col` are
#'   preferentially retained under quality-weighted loss.
#' @param quality_strength,edge_strength Nonnegative loss-model strengths.
#' @param top_k Ranking depth for ranked results.
#' @param result_id Identifier for the assessed section/result.
#' @param reference_scale Comparator reference scale.
#' @param seed Master seed. Each scenario receives a deterministic derived seed.
#' @param preflight Whether to run [sparq_validate_workflow()] before the
#'   scenario assessments.
#' @param ... Additional arguments passed to [sparq_assess_workflow()], such as
#'   `reliability_tolerance`, `required_reliability`, or `cache_dir`.
#'
#' @return A `sparq_procurement_assessment` object containing the shared
#'   reference result, scenario-specific assessments, a compact scenario table,
#'   loss audits, quality profile, settings, and an explicitly non-corrective
#'   interpretation.
#' @export
#'
#' @examples
#' spots <- data.frame(
#'   value = rnorm(60), x = runif(60), y = runif(60),
#'   library_size = rexp(60, rate = 1 / 1000)
#' )
#' assessment <- sparq_assess_procurement(
#'   data = spots,
#'   analysis_function = function(x) mean(x$value),
#'   output_type = "scalar",
#'   x_col = "x", y_col = "y", quality_col = "library_size",
#'   preset = "quick", n_iterations = 10, min_iterations = 5,
#'   instability_bootstrap_B = 20, verbose = FALSE
#' )
#' summary(assessment)
sparq_assess_procurement <- function(
    data, analysis_function,
    output_type = c("scalar", "ranked", "partition", "graph"),
    comparator = NULL,
    partition_graph = NULL,
    x_col = NULL, y_col = NULL, quality_col = NULL, scenarios = NULL,
    retention = NULL, n_iterations = NULL, preset = "standard",
    quality_direction = c("higher_quality_retained", "lower_quality_retained"),
    quality_strength = 1, edge_strength = 1, top_k = 100,
    result_id = "result", reference_scale = 1, seed = 1, full_result = NULL,
    preflight = TRUE, verbose = NULL, ...) {

  output_type <- match.arg(output_type)
  quality_direction <- match.arg(quality_direction)
  validated_partition_graph <- if (output_type == "partition") {
    if (is.null(partition_graph)) {
      stop("partition_graph is required for a partition assessment; supply one fixed tissue-geometry evaluation graph defined independently of the domain method before perturbation.", call. = FALSE)
    }
    .sparq_spatial_partition_edges(partition_graph)
  } else {
    NULL
  }
  sparq_check_number(reference_scale, "reference_scale")
  sparq_check_number(seed, "seed", 0, integer = TRUE)
  sparq_check_number(quality_strength, "quality_strength", 0)
  sparq_check_number(edge_strength, "edge_strength", 0)

  if (!is.data.frame(data) || !nrow(data)) {
    stop("data must be a nonempty data.frame.", call. = FALSE)
  }
  if (!is.function(analysis_function)) {
    stop("analysis_function must be a function.", call. = FALSE)
  }
  if (!is.null(comparator) && !is.function(comparator)) {
    stop("comparator must be NULL or a function.", call. = FALSE)
  }
  if (xor(is.null(x_col), is.null(y_col))) {
    stop("Supply both x_col and y_col, or neither.", call. = FALSE)
  }

  has_coordinates <- !is.null(x_col)
  if (has_coordinates) {
    if (!is.character(x_col) || !is.character(y_col) || length(x_col) != 1L ||
        length(y_col) != 1L || !all(c(x_col, y_col) %in% names(data)) ||
        !is.numeric(data[[x_col]]) || !is.numeric(data[[y_col]]) ||
        any(!is.finite(data[[x_col]])) || any(!is.finite(data[[y_col]]))) {
      stop("x_col and y_col must name finite numeric columns in data.", call. = FALSE)
    }
  }

  has_quality <- !is.null(quality_col)
  if (has_quality && (!is.character(quality_col) || length(quality_col) != 1L ||
      !quality_col %in% names(data) || !is.numeric(data[[quality_col]]) ||
      any(!is.finite(data[[quality_col]])))) {
    stop("quality_col must name one finite numeric column in data.", call. = FALSE)
  }

  supported_scenarios <- "uniform_random"
  if (has_coordinates) {
    supported_scenarios <- c(supported_scenarios, "contiguous_hole", "edge_weighted")
  }
  if (has_quality) {
    supported_scenarios <- c(supported_scenarios, "quality_weighted")
  }
  if (is.null(scenarios)) {
    scenarios <- supported_scenarios
  }
  allowed_scenarios <- c(
    "uniform_random", "contiguous_hole", "edge_weighted", "quality_weighted"
  )
  if (!is.character(scenarios) || !length(scenarios) || anyNA(scenarios) ||
      anyDuplicated(scenarios) || any(!scenarios %in% allowed_scenarios)) {
    stop("scenarios must be unique allowed scenario names.", call. = FALSE)
  }
  unavailable <- setdiff(scenarios, supported_scenarios)
  if (length(unavailable)) {
    stop(
      "Requested scenario(s) require unavailable input columns: ",
      paste(unavailable, collapse = ", "), ".",
      call. = FALSE
    )
  }

  if (!is.logical(preflight) || length(preflight) != 1L || is.na(preflight)) {
    stop("preflight must be TRUE or FALSE.", call. = FALSE)
  }
  resolved <- sparq_resolve_preset(
    preset = preset, retention = retention, n_iterations = n_iterations,
    verbose = verbose
  )
  retention <- resolved$retention
  n_iterations <- resolved$n_iterations
  verbose <- resolved$verbose

  sparq_inform(
    paste0("Procurement assessment: running one reference analysis and ",
      length(scenarios), " declared support-loss scenario(s)."),
    verbose
  )

  preflight_result <- NULL
  if (preflight) {
    preflight_result <- sparq_validate_workflow(
      data = data, analysis_function = analysis_function,
      output_type = output_type, stress_model = "uniform_random",
      x_col = x_col, y_col = y_col, partition_graph = partition_graph,
      seed = seed, verbose = verbose
    )
  }

  reference_result <- if (!is.null(full_result)) {
    full_result
  } else if (!is.null(preflight_result)) {
    preflight_result$reference_result
  } else {
    sparq_with_seed(
      sparq_seed(seed, 0L, 401L),
      analysis_function(data)
    )
  }

  make_loss_model <- function(scenario) {
    switch(
      scenario,
      uniform_random = NULL,
      contiguous_hole = sparq_define_loss_model(type = "contiguous_hole"),
      edge_weighted = sparq_define_loss_model(
        type = "edge_weighted", edge_strength = edge_strength
      ),
      quality_weighted = sparq_define_loss_model(
        type = "quality_weighted", quality_col = quality_col,
        quality_direction = quality_direction,
        quality_strength = quality_strength
      )
    )
  }

  assessments <- vector("list", length(scenarios))
  names(assessments) <- scenarios
  scenario_rows <- vector("list", length(scenarios))

  for (index in seq_along(scenarios)) {
    scenario <- scenarios[[index]]
    model <- make_loss_model(scenario)
    sparq_inform(
      paste0("Procurement scenario ", index, "/", length(scenarios), ": ", scenario, "."),
      verbose
    )
    assessment <- sparq_assess_workflow(
      data = data,
      analysis_function = analysis_function,
      output_type = output_type,
      comparator = comparator,
      partition_graph = partition_graph,
      stress_model = "uniform_random",
      retention = retention,
      n_iterations = n_iterations,
      top_k = top_k,
      x_col = x_col,
      y_col = y_col,
      result_id = paste0(result_id, "__", scenario),
      reference_scale = reference_scale,
      seed = sparq_seed(seed, index, 402L),
      preset = preset,
      verbose = verbose,
      loss_model = model,
      full_result = reference_result,
      keep_perturbed_results = TRUE,
      ...
    )
    assessment$procurement_scenario <- scenario
    assessment$procurement_loss_model <- model
    assessments[[scenario]] <- assessment

    summary_row <- assessment$summary[1, , drop = FALSE]
    summary_row$scenario <- scenario
    summary_row$loss_model <- if (is.null(model)) "uniform_random" else model$type
    summary_row$scenario_seed <- assessment$settings$seed
    if (is.data.frame(assessment$reliability_decision) &&
        nrow(assessment$reliability_decision) == 1L) {
      summary_row$reliability_decision <- assessment$reliability_decision$decision[1]
      summary_row$reliability_lower_confidence_bound <-
        assessment$reliability_decision$lower_confidence_bound[1]
      summary_row$reliability_upper_confidence_bound <-
        assessment$reliability_decision$upper_confidence_bound[1]
    } else {
      summary_row$reliability_decision <- NA_character_
      summary_row$reliability_lower_confidence_bound <- NA_real_
      summary_row$reliability_upper_confidence_bound <- NA_real_
    }
    scenario_rows[[index]] <- summary_row
  }

  scenario_summary <- sparq_bind_rows(scenario_rows)
  scenario_summary <- scenario_summary[match(scenarios, scenario_summary$scenario), , drop = FALSE]
  rownames(scenario_summary) <- NULL

  quality_profile <- if (has_quality) {
    values <- data[[quality_col]]
    data.frame(
      quality_column = quality_col,
      n_spots = length(values),
      minimum = min(values),
      q25 = unname(stats::quantile(values, 0.25)),
      median = stats::median(values),
      q75 = unname(stats::quantile(values, 0.75)),
      maximum = max(values),
      stringsAsFactors = FALSE
    )
  } else {
    NULL
  }

  decisions <- scenario_summary$reliability_decision
  interpretation <- if (all(is.na(decisions))) {
    "Scenario support is descriptive because no tolerance-based reliability decision was requested. SPARQ does not correct batch effects or impute absent tissue."
  } else if (all(decisions == "supported", na.rm = TRUE)) {
    "The result was supported under every evaluated procurement-loss scenario. This is sensitivity evidence conditional on those declared scenarios, not a correction of missing tissue or batch effects."
  } else {
    "At least one evaluated procurement-loss scenario was not supported or remained inconclusive. The result should be interpreted conditional on the available spatial support; SPARQ does not correct batch effects or impute absent tissue."
  }

  out <- list(
    result_id = result_id,
    output_type = output_type,
    reference_result = reference_result,
    assessments = assessments,
    scenario_summary = scenario_summary,
    scenario_loss_audits = lapply(assessments, `[[`, "loss_audits"),
    input_provenance = assessments[[1]]$input_provenance,
    preflight = preflight_result,
    quality_profile = quality_profile,
    settings = list(
      scenarios = scenarios,
      retention = retention,
      n_iterations = n_iterations,
      preset = preset,
      x_col = x_col,
      y_col = y_col,
      quality_col = quality_col,
      quality_direction = quality_direction,
      quality_strength = quality_strength,
      edge_strength = edge_strength,
      reference_scale = reference_scale,
      seed = seed,
      partition_graph_role = if (is.null(validated_partition_graph)) NA_character_ else .sparq_partition_graph_role(),
      partition_graph_fingerprint = if (is.null(validated_partition_graph)) NA_character_ else sparq_fingerprint(validated_partition_graph),
      partition_instability_rule = if (is.null(validated_partition_graph)) NA_character_ else .sparq_partition_instability_rule()
    ),
    interpretation = interpretation
  )
  class(out) <- "sparq_procurement_assessment"
  sparq_inform("Procurement assessment completed; no correction was applied.", verbose)
  out
}

#' Adaptively assess one result across declared support-loss scenarios
#'
#' Runs a single reference analysis, then evaluates each declared loss model
#' independently with [sparq_assess_adaptive()].  Each scenario has its own
#' stopping decision, confidence sequence, failures, and loss audit.  This is
#' deliberately separate from [sparq_assess_adaptive()], which remains the
#' one-analysis, one-loss-model interface.
#'
#' @param data,analysis_function,x_col,y_col,quality_col,scenarios,
#'   quality_direction,quality_strength,edge_strength,result_id,
#'   reference_scale,seed,verbose See [sparq_assess_procurement()].
#' @param output_type One of `"scalar"`, `"ranked"`, `"partition"`, or
#'   `"graph"`.
#' @param comparator,partition_graph See
#'   [sparq_assess_procurement()]. A partition assessment always requires its
#'   declared fixed tissue-geometry evaluation graph, including with a custom
#'   comparator.
#' @param top_k Ranking depth for a ranked result.
#' @param retention Fraction of spots retained in every scenario.
#' @param stopping_mode Adaptive rule. The default is cutoff-free
#'   `"precision"`; `"calibrated_support"` and
#'   `"reliability_certificate"` are available only with their corresponding
#'   caller-supplied thresholds.
#' @param target_half_width Maximum half-width of the simultaneous median
#'   instability interval for cutoff-free precision stopping.
#' @param support_threshold Optional calibrated support threshold.
#' @param reliability_tolerance Optional normalized comparator distance that is
#'   considered preserved.
#' @param required_reliability Required fraction of preserved perturbations.
#' @param reliability_confidence Confidence level used for each scenario's
#'   confidence sequence.
#' @param batch_size,min_iterations,max_iterations Adaptive stopping controls.
#' @param ... Further arguments passed to [sparq_assess_adaptive()].
#'
#' @return A `sparq_procurement_adaptive_assessment` with one independent
#'   adaptive assessment per support-loss scenario.
#' @export
sparq_assess_procurement_adaptive <- function(
    data, analysis_function,
    output_type = c("scalar", "ranked", "partition", "graph"),
    comparator = NULL,
    partition_graph = NULL,
    x_col = NULL, y_col = NULL, quality_col = NULL, scenarios = NULL,
    retention = 0.75, quality_direction = c("higher_quality_retained", "lower_quality_retained"),
    quality_strength = 1, edge_strength = 1, top_k = 100,
    result_id = "result", reference_scale = 1, seed = 1, full_result = NULL,
    stopping_mode = NULL, target_half_width = 0.05,
    support_threshold = NULL, reliability_tolerance = NULL,
    required_reliability = 0.9,
    reliability_confidence = 0.95, batch_size = 10,
    min_iterations = 50, max_iterations = 100, verbose = NULL, ...) {

  output_type <- match.arg(output_type)
  quality_direction <- match.arg(quality_direction)
  validated_partition_graph <- if (output_type == "partition") {
    if (is.null(partition_graph)) {
      stop("partition_graph is required for a partition assessment; supply one fixed tissue-geometry evaluation graph defined independently of the domain method before perturbation.", call. = FALSE)
    }
    .sparq_spatial_partition_edges(partition_graph)
  } else {
    NULL
  }
  if (!is.data.frame(data) || !nrow(data)) {
    stop("data must be a nonempty data.frame.", call. = FALSE)
  }
  if (!is.function(analysis_function)) {
    stop("analysis_function must be a function.", call. = FALSE)
  }
  if (!is.null(comparator) && !is.function(comparator)) {
    stop("comparator must be NULL or a function.", call. = FALSE)
  }
  if (xor(is.null(x_col), is.null(y_col))) {
    stop("Supply both x_col and y_col, or neither.", call. = FALSE)
  }
  has_coordinates <- !is.null(x_col)
  if (has_coordinates && (!is.character(x_col) || !is.character(y_col) ||
      length(x_col) != 1L || length(y_col) != 1L ||
      !all(c(x_col, y_col) %in% names(data)) ||
      !is.numeric(data[[x_col]]) || !is.numeric(data[[y_col]]) ||
      any(!is.finite(data[[x_col]])) || any(!is.finite(data[[y_col]])))) {
    stop("x_col and y_col must name finite numeric columns in data.", call. = FALSE)
  }
  has_quality <- !is.null(quality_col)
  if (has_quality && (!is.character(quality_col) || length(quality_col) != 1L ||
      !quality_col %in% names(data) || !is.numeric(data[[quality_col]]) ||
      any(!is.finite(data[[quality_col]])))) {
    stop("quality_col must name one finite numeric column in data.", call. = FALSE)
  }
  sparq_check_number(retention, "retention", .Machine$double.eps, 1)
  if (!is.null(support_threshold)) {
    sparq_check_number(support_threshold, "support_threshold", 0, 1)
  }
  if (!is.null(reliability_tolerance)) {
    sparq_check_number(reliability_tolerance, "reliability_tolerance", 0)
  }
  resolved_stopping_mode <- if (is.null(stopping_mode)) {
    if (!is.null(reliability_tolerance)) {
      "reliability_certificate"
    } else if (!is.null(support_threshold)) {
      "calibrated_support"
    } else {
      "precision"
    }
  } else {
    match.arg(stopping_mode,
      c("precision", "calibrated_support", "reliability_certificate"))
  }
  if (!is.null(support_threshold) && !is.null(reliability_tolerance)) {
    stop("Supply either support_threshold or reliability_tolerance, not both.",
      call. = FALSE)
  }
  if (resolved_stopping_mode == "precision" &&
      (!is.null(support_threshold) || !is.null(reliability_tolerance))) {
    stop("precision stopping does not use a decision threshold.", call. = FALSE)
  }
  if (resolved_stopping_mode == "calibrated_support" &&
      is.null(support_threshold)) {
    stop("calibrated_support stopping requires support_threshold.",
      call. = FALSE)
  }
  if (resolved_stopping_mode == "reliability_certificate" &&
      is.null(reliability_tolerance)) {
    stop("reliability_certificate stopping requires reliability_tolerance.",
      call. = FALSE)
  }
  if (resolved_stopping_mode == "precision") {
    sparq_check_number(target_half_width, "target_half_width",
      .Machine$double.eps)
  }
  if (resolved_stopping_mode == "reliability_certificate") {
    sparq_check_number(required_reliability, "required_reliability",
      .Machine$double.eps, 1 - .Machine$double.eps)
    sparq_check_number(reliability_confidence, "reliability_confidence",
      .Machine$double.eps, 1 - .Machine$double.eps)
  }
  sparq_check_number(batch_size, "batch_size", 1, integer = TRUE)
  sparq_check_number(min_iterations, "min_iterations", 2, integer = TRUE)
  sparq_check_number(max_iterations, "max_iterations", min_iterations, integer = TRUE)
  sparq_check_number(seed, "seed", 0, integer = TRUE)
  sparq_check_number(reference_scale, "reference_scale")
  if (output_type == "ranked") sparq_check_number(top_k, "top_k", 1, integer = TRUE)

  supported_scenarios <- "uniform_random"
  if (has_coordinates) supported_scenarios <- c(supported_scenarios, "contiguous_hole", "edge_weighted")
  if (has_quality) supported_scenarios <- c(supported_scenarios, "quality_weighted")
  allowed_scenarios <- c("uniform_random", "contiguous_hole", "edge_weighted", "quality_weighted")
  if (is.null(scenarios)) scenarios <- supported_scenarios
  if (!is.character(scenarios) || !length(scenarios) || anyNA(scenarios) ||
      anyDuplicated(scenarios) || any(!scenarios %in% allowed_scenarios)) {
    stop("scenarios must be unique allowed scenario names.", call. = FALSE)
  }
  unavailable <- setdiff(scenarios, supported_scenarios)
  if (length(unavailable)) {
    stop("Requested scenario(s) require unavailable input columns: ",
      paste(unavailable, collapse = ", "), ".", call. = FALSE)
  }

  if (is.null(comparator) && output_type == "partition") {
    comparator <- function(full_result, perturbed_result) {
      sparq_compare_partition(full_result, perturbed_result,
        edges = partition_graph)
    }
  } else if (is.null(comparator)) {
    comparator <- switch(output_type,
      scalar = sparq_compare_scalar,
      ranked = function(full_result, perturbed_result) {
        sparq_compare_ranked(full_result, perturbed_result, k = top_k)
      },
      graph = sparq_compare_graph
    )
  }
  reference_result <- if (is.null(full_result)) {
    sparq_with_seed(sparq_seed(seed, 0L, 501L), analysis_function(data))
  } else {
    full_result
  }
  make_loss_model <- function(scenario) {
    switch(scenario,
      uniform_random = NULL,
      contiguous_hole = sparq_define_loss_model(type = "contiguous_hole"),
      edge_weighted = sparq_define_loss_model(type = "edge_weighted", edge_strength = edge_strength),
      quality_weighted = sparq_define_loss_model(
        type = "quality_weighted", quality_col = quality_col,
        quality_direction = quality_direction, quality_strength = quality_strength
      )
    )
  }

  assessments <- setNames(vector("list", length(scenarios)), scenarios)
  rows <- vector("list", length(scenarios))
  for (index in seq_along(scenarios)) {
    scenario <- scenarios[[index]]
    model <- make_loss_model(scenario)
    assessments[[scenario]] <- sparq_assess_adaptive(
      data = data, analysis_function = analysis_function, comparator = comparator,
      stress_model = "uniform_random", retention = retention,
      stopping_mode = resolved_stopping_mode,
      target_half_width = target_half_width,
      support_threshold = support_threshold,
      reliability_tolerance = reliability_tolerance,
      required_reliability = required_reliability,
      reliability_confidence = reliability_confidence,
      batch_size = batch_size, min_iterations = min_iterations,
      max_iterations = max_iterations, result_id = paste0(result_id, "__", scenario),
      x_col = x_col, y_col = y_col, reference_scale = reference_scale,
      seed = sparq_seed(seed, index, 502L), full_result = reference_result,
      loss_model = model, ...
    )
    fit <- assessments[[scenario]]
    rows[[index]] <- cbind(
      data.frame(scenario = scenario,
        loss_model = if (is.null(model)) "uniform_random" else model$type,
        stringsAsFactors = FALSE),
      fit$summary,
      fit$adaptive_decision
    )
  }
  scenario_summary <- sparq_bind_rows(rows)
  out <- list(
    result_id = result_id, output_type = output_type,
    reference_result = reference_result, assessments = assessments,
    scenario_summary = scenario_summary,
    scenario_loss_audits = lapply(assessments, `[[`, "loss_audits"),
    input_provenance = sparq_input_provenance(data),
    settings = list(scenarios = scenarios, retention = retention, top_k = top_k,
      x_col = x_col, y_col = y_col, quality_col = quality_col,
      quality_direction = quality_direction, quality_strength = quality_strength,
      edge_strength = edge_strength, stopping_mode = resolved_stopping_mode,
      target_half_width = target_half_width,
      support_threshold = support_threshold,
      reliability_tolerance = reliability_tolerance,
      required_reliability = required_reliability,
      reliability_confidence = reliability_confidence, batch_size = batch_size,
      min_iterations = min_iterations, max_iterations = max_iterations,
      reference_scale = reference_scale, seed = seed,
      partition_graph_role = if (is.null(validated_partition_graph)) NA_character_ else .sparq_partition_graph_role(),
      partition_graph_fingerprint = if (is.null(validated_partition_graph)) NA_character_ else sparq_fingerprint(validated_partition_graph),
      partition_instability_rule = if (is.null(validated_partition_graph)) NA_character_ else .sparq_partition_instability_rule()),
    interpretation = "Each declared support-loss scenario was evaluated independently with adaptive stopping. SPARQ assesses sensitivity; it does not reconstruct unavailable tissue or correct the original analysis."
  )
  class(out) <- c("sparq_procurement_adaptive_assessment", "sparq_procurement_assessment")
  out
}

#' @export
print.sparq_procurement_assessment <- function(x, ...) {
  cat("<SPARQ procurement assessment: ", x$result_id, ">\n", sep = "")
  cat("  Output type: ", x$output_type, "; scenarios: ",
    paste(x$scenario_summary$scenario, collapse = ", "), "\n", sep = "")
  cat("  Reference result was shared across scenarios.\n")
  for (index in seq_len(nrow(x$scenario_summary))) {
    row <- x$scenario_summary[index, , drop = FALSE]
    if (identical(row$decision_mode[[1]], "precision")) {
      cat("  ", row$scenario, ": instability ",
        format(row$instability_median, digits = 4), "; interval [",
        format(row$sequential_instability_ci_low, digits = 4), ", ",
        format(row$sequential_instability_ci_high, digits = 4), "]; ",
        row$decision[[1]], "\n", sep = "")
    } else {
      decision <- if (!"reliability_decision" %in% names(row) ||
        is.na(row$reliability_decision[[1]])) {
        row$decision[[1]]
      } else {
        row$reliability_decision[[1]]
      }
      cat("  ", row$scenario, ": support ",
        format(row$support_quality, digits = 4), "; decision ", decision,
        "\n", sep = "")
    }
  }
  invisible(x)
}

#' @export
summary.sparq_procurement_assessment <- function(object, ...) {
  object$scenario_summary
}

#' @export
as.data.frame.sparq_procurement_assessment <- function(x, row.names = NULL,
                                                       optional = FALSE, ...) {
  as.data.frame(summary(x), row.names = row.names, optional = optional, ...)
}

#' @export
plot.sparq_procurement_assessment <- function(x, ...) {
  table <- x$scenario_summary
  if (!nrow(table)) {
    stop("No procurement scenarios are available to plot.", call. = FALSE)
  }
  values <- as.numeric(table$support_quality)
  graphics::barplot(
    values,
    names.arg = table$scenario,
    ylim = c(0, max(1, values, na.rm = TRUE)),
    col = "#2F6B9A",
    ylab = "Support quality",
    main = "Support across declared procurement-loss scenarios",
    ...
  )
  invisible(x)
}

#' Export a procurement-aware SPARQ assessment
#'
#' Writes the shared reference result, scenario summary, loss audits, settings,
#' and one complete [sparq_report()] bundle per scenario. No files are written
#' when `output_dir` is `NULL`.
#'
#' @param assessment A `sparq_procurement_assessment` returned by
#'   [sparq_assess_procurement()].
#' @param output_dir Optional new directory for exported files.
#' @param include_plots Whether each scenario report should include a PDF plot.
#' @param verbose Whether to print export progress.
#'
#' @return A list containing the in-memory scenario reports and written paths.
#' @export
sparq_report_procurement <- function(assessment, output_dir = NULL,
                                     include_plots = TRUE, verbose = TRUE) {
  if (!inherits(assessment, "sparq_procurement_assessment")) {
    stop("assessment must be a sparq_procurement_assessment.", call. = FALSE)
  }
  if (!is.logical(include_plots) || length(include_plots) != 1L || is.na(include_plots)) {
    stop("include_plots must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(output_dir) && (!is.character(output_dir) || length(output_dir) != 1L ||
      is.na(output_dir) || !nzchar(output_dir))) {
    stop("output_dir must be one nonempty path or NULL.", call. = FALSE)
  }
  if (!is.null(output_dir) && dir.exists(output_dir) &&
      length(list.files(output_dir, all.files = TRUE, no.. = TRUE))) {
    stop("output_dir already exists and is not empty.", call. = FALSE)
  }

  reports <- vector("list", length(assessment$assessments))
  names(reports) <- names(assessment$assessments)
  output_files <- list()
  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.table(
      assessment$scenario_summary,
      file.path(output_dir, "procurement_scenario_summary.tsv"),
      sep = "\t", row.names = FALSE, quote = FALSE
    )
    output_files$scenario_summary <- file.path(output_dir, "procurement_scenario_summary.tsv")
    if (is.data.frame(assessment$quality_profile)) {
      utils::write.table(
        assessment$quality_profile,
        file.path(output_dir, "quality_profile.tsv"),
        sep = "\t", row.names = FALSE, quote = FALSE
      )
      output_files$quality_profile <- file.path(output_dir, "quality_profile.tsv")
    }
    utils::write.table(
      data.frame(setting = names(assessment$settings), value = vapply(
        assessment$settings, function(value) paste(as.character(value), collapse = ";"), character(1)
      )),
      file.path(output_dir, "procurement_settings.tsv"),
      sep = "\t", row.names = FALSE, quote = FALSE
    )
    output_files$settings <- file.path(output_dir, "procurement_settings.tsv")
    saveRDS(assessment$reference_result, file.path(output_dir, "shared_reference_result.rds"))
    output_files$reference_result <- file.path(output_dir, "shared_reference_result.rds")
    provenance_assessment <- list(
      result_id = assessment$result_id,
      output_type = assessment$output_type,
      full_result = assessment$reference_result,
      summary = assessment$scenario_summary,
      settings = assessment$settings,
      input_provenance = assessment$input_provenance
    )
    output_files <- c(
      output_files,
      sparq_write_reproducibility_bundle(provenance_assessment, output_dir)
    )
  }

  for (scenario in names(assessment$assessments)) {
    scenario_dir <- if (is.null(output_dir)) NULL else file.path(output_dir, scenario)
    reports[[scenario]] <- sparq_report(
      assessment$assessments[[scenario]], output_dir = scenario_dir,
      include_plots = include_plots, verbose = verbose
    )
  }
  if (!is.null(output_dir)) {
    saveRDS(assessment, file.path(output_dir, "procurement_assessment.rds"))
    output_files$assessment <- file.path(output_dir, "procurement_assessment.rds")
  }
  structure(
    list(
      result_id = assessment$result_id,
      scenario_summary = assessment$scenario_summary,
      scenario_reports = reports,
      reproducibility_manifest = sparq_reproducibility_manifest(list(
        result_id = assessment$result_id,
        output_type = assessment$output_type,
        full_result = assessment$reference_result,
        summary = assessment$scenario_summary,
        settings = assessment$settings,
        input_provenance = assessment$input_provenance
      )),
      output_files = output_files,
      interpretation = assessment$interpretation
    ),
    class = "sparq_procurement_report"
  )
}
