# Network comparator invariants

## Result contract

- A network result declares source and target nodes, finite edge weights,
  directionality, optional layer identities, and every node whose edges the
  method could evaluate in that run.
- Reference and perturbed networks must use the same directionality, layer
  semantics, and weight semantics.
- Undirected endpoints are canonicalized before comparison.
- Duplicate edge identities are rejected; the method adapter must define any
  aggregation.
- Self-loops are ordinary edges.

## Primary instability

- Signed weights are split into positive and negative channels.
- The primary instability is the Ruzicka (weighted Jaccard) distance over every
  nonzero edge of both networks:
  `1 - sum(min(reference, perturbed)) / sum(max(reference, perturbed))`.
- An edge whose endpoint was lost in the perturbed run has perturbed weight 0.
  Node loss therefore costs the share of edge weight that node carried.
- Without node loss, the primary instability equals weighted-Jaccard
  disagreement on commonly evaluable nodes.
- Binary unit-weight networks reduce to edge-Jaccard distance.
- A nonempty reference compared with an empty perturbed network has
  instability 1.

## Unassessable reference

- A reference network with no nonzero edges is unassessable. The comparator
  stops with an error, and `sparq_assess()`, `sparq_assess_adaptive()`, and
  `sparq_validate_workflow()` stop before any perturbation is run.

## Reported components

- `full_weighted_disagreement` (equal to `instability`).
- Common-node components: `edge_weighted_disagreement`, topology, magnitude,
  composition, and shared-edge sign disagreement.
- Node coverage: reference and perturbed coverage and
  `node_coverage_disagreement`.
- Edge counts for the full networks and for the common-node subnetworks.

## Validation evidence

- Regression tests cover the binary-Jaccard special case, mass-proportional
  node loss, equality with the common-node score when no node is lost, sign,
  direction, weight, layers, self-loops, duplicate edges, empty perturbed
  networks, and fail-closed empty references through the public workflow path.
