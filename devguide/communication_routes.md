# Which residues could carry an allosteric signal?

[Four-node example](../examples/check_communication_routes.py) ·
[Search tests](../tests/test_communication.py) ·
[Ensemble tests](../tests/test_ensemble_routes.py) ·
[Abl replay](ensemble_site_relay_panel.md) ·
[AlloMT #75](https://git.uibcdf.org/MolI/allomt/issues/75)

AlloMT can propose communication paths between two selected regions,
compare alternative paths across models and predict which path remains
in a graph after excluding an intermediate. The evidence concerns the
supplied model. Establishing that a particular residue transmits a
functional effect requires an independent test.

## What can be asked today?

| Question | Operation | Evidence and limits |
| --- | --- | --- |
| How do I obtain a graph? | [`build_motion_network`](pdz2_motion.md#build-a-motion-network) or a [`CommunicationModel`](../src/allomt/communication.py) from a provider | Correlations and contacts per representative atom. Declare alignment, sampling, contact definition and atom correspondence. |
| Which routes connect two regions? | [`compare_communication_routes`](archive/first_scientific_workflow.md#comparing-communication-routes-and-perturbations) | Ranked loopless paths per configuration, signed steps and evidence for each nominated path across all models. Endpoints come from the caller. |
| How does unit current divide among alternatives? | [`assess_communication_flow`](communication_flow.md) | Current per contact and intermediate for one pair of reference nodes. The largest current can occur off the leading path. |
| Does an intermediate matter? | `CommunicationAnalysis.perturbations` | Mask an exclusive intermediate on competing routes and inspect the surviving leader and cost, or disconnection. The remaining correlations stay fixed. |
| Do the contacts ever coexist? | [`compare_ensemble_routes`](archive/first_scientific_workflow.md#measuring-route-support-in-ensembles) | Joint support, edge frequencies, coverage and bounds on missing frames. A [route family](archive/first_scientific_workflow.md#testing-coexistence-and-redundancy-among-routes) measures redundancy and support lost to a mask among the supplied paths. |
| Is the site available at the same time? | [`compare_ensemble_site_availability`](archive/first_scientific_workflow.md#joining-site-availability-with-route-support) | Joint site and path support using the same frames and weights. |
| Does a complete path improve a prediction? | [`evaluate_ensemble_site_relay_panel`](ensemble_site_relay_panel.md) | Compare a predefined structural endpoint using accessibility, a shared edge and complete routes. Inspect unresolved cases separately. |

AlloMT's question here concerns residues on a molecular structure.
[Conformational transition paths](COMPONENT_RESPONSIBILITIES.md#distinctions-that-prevent-accidental-overlap)
between kinetic states are a separate question coordinated with LandscapeMT.

## Find two alternatives

Run the [example](../examples/check_communication_routes.py) from the
repository root with NetworkX. Add Ackredit for the second command.

```bash
PYTHONPATH=src python -B examples/check_communication_routes.py
PYTHONPATH=src python -B examples/check_communication_routes.py --bibtex
```

The reference has one atom per group, so the two zero-based indices
coincide in this example. On molecular inputs, distinguish atom and
group indices from deposited residue identifiers. Use one representative
per group and inspect unmapped selections. The search connects source
0 to receiver 3 through residues 1 or 2.

Supply numerical correlations on both sides of each contact. Use paired
NaNs for an undefined observation. A Boolean mask cannot supply edge
strengths. For fixed routes supply an ordered sequence or iterator of
atoms. A set identifies membership but loses adjacency.
[Input controls](decision_boundaries.md#path-order-and-correlation-type)

```text
         1
       /   \
      0     3
       \   /
         2
```

The contact cost is −ln |correlation|. Each route cost is the sum of
its step costs. The first model assigns correlations −0.4 and +0.4
via 1, and +0.2 and +0.2 via 2. The costs are 1.833 and 3.219. The
second model exchanges the magnitudes. The signs remain available
for inspection. The cost cannot determine excitation, inhibition or
temporal direction.

| Model | Leading path | Alternative | Mask on leader | Surviving path |
| --- | --- | --- | --- | --- |
| First | 0 → 1 → 3 | 0 → 2 → 3 | 1 | 0 → 2 → 3 |
| Second | 0 → 2 → 3 | 0 → 1 → 3 | 2 | 0 → 1 → 3 |

Use `configuration.paths` for each ranking. The union in `analysis.routes`
orders candidates by support, appearances in ranked lists, median
cost and atom indices. An unranked path can still be supported.
Inspect each step for a missing contact, undefined correlation or
magnitude below threshold. Zero correlation always excludes the step.
`max_paths` limits each list. Equal-cost alternatives at the boundary
may be omitted. With `mask_across_configurations=True` the same masks
are evaluated in every configuration with a baseline route.

[Method credit](scientific_credit.md#which-references-appear) distinguishes
[Sethi et al.](https://doi.org/10.1073/pnas.0810961106) for the
correlation-weighted network, [Van Wart et al.](https://doi.org/10.1021/ct4008603)
for considering suboptimal paths and NetworkX for the executed search.
AlloMT uses NetworkX's shortest simple paths. It does not run WISP.

## Test the paths on separate frames

Freeze the two paths. Now give each of their four edges exactly 50%
support in two different ensembles of two equally weighted frames.

| Ensemble | Contacts in frame 0 | Contacts in frame 1 | Support per path | At least one path |
| --- | --- | --- | ---: | ---: |
| Coincident | 0–1, 1–3 | 0–2, 2–3 | 1/2 | 1 |
| Staggered | 0–1, 0–2 | 1–3, 2–3 | 0 | 0 |

Every edge has identical marginal support in the two ensembles. In the
second ensemble neither route ever exists in a single frame. Omitting
all paths through residue 1 loses half of the first ensemble's support
and zero in the second. A graph constructed from average contacts alone
cannot reveal this difference. Simultaneous contact support is a
geometric criterion. It cannot exclude propagation through a sequence
of contacts at different times.

## What the molecular examples establish

- [TcTIM](../examples/compare_communication_routes.py) uses a MolSysMT
  contact map and ElastNetMT correlations. The [state comparison](validation/state_mechanism_execution.json)
  records different leading routes in five of six settings for one
  selected site. The [villin and TcTIM frames](validation/route_family_execution.json)
  exercise coexistence and loss of support on masking.
- [Abl](occupied_site_routes.md) uses a different, geometric protocol.
  Its template nominates Phe512 → Met515 → Lys486 → Lys527 and
  Phe512 → Ile508 → Leu490 → Lys486 → Lys527. The last step is a
  declared helix-proximity criterion. Both the full-path rule and
  Lys486–Lys527 alone agree with four of four resolved structural
  outcomes. The fifth lacks an endpoint. The upstream residues add
  no discrimination in those deposits. The [controlled contact edits](ensemble_site_relay_panel.md)
  examine when the extra requirements can change the answer.
- [Three-site linkage](three_site_linkage.md) quantifies a thermodynamic
  interaction. Its inputs specify no contacts. Either path in the
  four-node example is compatible with the same input weights.

## A test of prediction

Choose the two endpoints, a functional readout and a simple baseline
before ranking. Discover routes on one set of runs, then measure joint
support and rerouting on independent runs. Compare intermediates unique
to competing hypotheses with matched controls. A useful next test would
ask whether those predictions distinguish held-out functional changes
beyond proximity, degree and a shared relay. Include evidence for folding
and site occupancy to interpret an intervention. Graph masking alone
cannot establish a mutational effect or a causal mechanism.
