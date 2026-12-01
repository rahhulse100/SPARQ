# Weighted-network comparator invariants

## Package scope

- Package: SPARQ 0.2.0.
- Starting Git ref: `de1576caa7e98159ec3528743d3e06b96d4cdeba`.
- Change scope: graph/network output construction, comparison, validation,
  localization, documentation, and regression tests.
- No scientific assessment is launched by this change.

## Comparator contract

- A network result declares source nodes, target nodes, finite edge weights,
  directionality, optional layer identities, and the complete set of nodes for
  which the method could evaluate edges.
- Reference and perturbed networks must use identical directionality.
- Comparison is restricted to nodes evaluable in both runs. Node availability
  is retained separately and is never silently counted as edge rewiring.
- Undirected endpoints are canonicalized before comparison.
- Duplicate edge identities are rejected; an adapter must explicitly define
  any method-specific aggregation.
- Signed weights are represented as separate positive and negative channels.
- The primary instability is sign-aware weighted Jaccard/Ruzicka distance:
  `1 - sum(min(channel_reference, channel_perturbed)) /
       sum(max(channel_reference, channel_perturbed))`.
- Binary unit-weight networks reduce exactly to ordinary edge-Jaccard distance.
- Raw topology, weight, magnitude, composition, sign, node-coverage, and edge
  support components are returned separately; the primary score is not the
  only retained result.
- Two networks with no nonzero comparable edges are unassessable and fail
  closed.

## Pipeline invariants

- Outer retention: not applicable; this change does not create outer data.
- Inner retention: not applicable; callers continue to supply it explicitly.
- Loss model: not applicable; callers continue to supply it explicitly.
- Iteration/stopping policy: unchanged by this comparator change.
- Seed policy: unchanged; comparison itself is deterministic.
- Input stage: native method result after a method-specific adapter constructs
  a declared `sparq_network_result`.
- Output stage: one comparison row per perturbation with all network components.
- Required artifacts for a future scientific run: native network outputs,
  standardized network results, complete comparison rows, evaluable-node sets,
  loss audits, seeds, settings, and per-iteration statuses.

## Validation evidence

- Regression tests prove the binary-Jaccard special case.
- Regression tests prove invariance to removed, unevaluable endpoints.
- Regression tests cover direction, sign, weight magnitude, layers, invalid
  duplicate edges, and output validation through the public workflow path.
- Package checks must pass before this implementation is used in a run.
