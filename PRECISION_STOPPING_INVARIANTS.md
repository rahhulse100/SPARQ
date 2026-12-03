# Cutoff-free adaptive stopping invariants

## Estimand

- The adaptive estimate is the median of completed, finite, nonnegative
  per-perturbation comparator instability values.
- The estimate remains continuous. Precision stopping never creates a
  reliable/unreliable label.
- Failed iterations are excluded from the median but remain counted and saved
  in the failure ledger. Precision cannot stop before the configured number of
  successful iterations.

## Sequential interval

- Evaluation occurs only at the batch looks determined before the run from
  `min_iterations`, `batch_size`, and `max_iterations`.
- At every look, SPARQ uses a distribution-free order-statistic confidence
  interval for the population median.
- The total error probability `1 - confidence` is divided equally across all
  planned looks. The union bound therefore gives simultaneous coverage across
  the complete set of possible stopping looks.
- Precision is reached only when the interval half-width is no greater than
  `target_half_width`.
- If the target is not reached, SPARQ stops at `max_iterations` and reports the
  achieved estimate and interval without changing their interpretation.

## Optional decision modes

- `precision` is the cutoff-free default.
- `calibrated_support` requires an explicit `support_threshold`.
- `reliability_certificate` requires an explicit `reliability_tolerance` and
  retains the beta-binomial-mixture anytime-valid confidence sequence.
- SPARQ rejects mixed precision and decision thresholds rather than silently
  selecting one.

## Reproducibility and artifacts

- Perturbation seeds, retained outputs, loss audits, comparison components,
  failures, every adaptive look, planned looks, confidence level, interval
  method, target half-width, and achieved half-width remain in the returned
  assessment.
- `keep_perturbed_results = TRUE` remains the default.
