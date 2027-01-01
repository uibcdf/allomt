# NMR and model-discrimination follow-ups

**Owner:** [AlloMT #95](https://git.uibcdf.org/MolI/allomt/issues/95).
This R18 increment follows [R17](sequential_validation.md). The researcher asked
for ten next milestones and continuous implementation where possible. The list
below is the assistant's commissioned work order, not a claim that the researcher
adopted its model assumptions or a universal allostery pipeline. N01–N13 and
P01–P10 retain their broad scope.

**Later receiving:** [R19](nmr_functional_validation.md) implements CHESCA SVD
and condition comparison, receives the published PKA tables and adds dependent
observation/uncertainty operations. Its records supersede the corresponding open
implementation statements below; missing empirical and provider evidence remains.

## Ten milestones and evidence

| Milestone | Delivered operation or finding | Remaining qualification |
| --- | --- | --- |
| 1. CHESPA | `analyze_chespa`: signed projections, angle, orthogonal shift and unresolved references. | Assigned molecular shift tables and independent two-state/fast-exchange evidence. |
| 2. CHESCA | `analyze_chesca_correlations`: signed Pearson pairs, absolute-correlation single-linkage cut and leave-one-condition sensitivity. | Functional binding/activation assignment and the original SVD stage are not implemented; molecular raw-table receiving is pending. |
| 3. HCN4 state nonadditivity | `decompose_substituent_nonadditivity`: observed four-ligand decomposition; published point values reproduced. | Independently calibrated populations, uncertainty propagation and prospective prediction. |
| 4. Paired replicate epistasis | `assess_replicate_epistasis`: resample complete WT/single/single/double blocks. | None of nine LacI double-mutant cycles meets the frozen same-date control rule. |
| 5. Two-step experiments | `plan_two_step_mechanism_measurements`: contingent second measurement with explicit joint likelihoods and per-branch budgets. | Empirical likelihood calibration; order effects and third measurements are outside this contract. |
| 6. Probability forecast quality | `assess_mechanism_forecasts`: original multiclass Brier score and paired baseline gain. | Held-out molecular experiment cohorts; score alone does not certify calibration. |
| 7. Shared assembly calibration | `bound_assembly_activity_contrast`: exact conditional bounds and attaining witnesses. | Matched assembly/activity data and evidence for invariant state activities. |
| 8. PFK execution diagnosis | Optional JSONL stage journal in the structural example; dominant completed cost isolated. | Complete mechanical replay remains outside the tested 60-second run; [TopoMT #206](https://git.uibcdf.org/MolI/topomt/issues/206) owns provider profiling. |
| 9. LandscapeMT receiving | Fresh installed/source import checks retained. | Still blocked by absent installation/native extension; [LandscapeMT #7](https://git.uibcdf.org/MolI/landscapemt/issues/7), [AlloMT #88](https://git.uibcdf.org/MolI/allomt/issues/88). |
| 10. Capability and case catalogue | R17 and R18 linked from COOKBOOK and all public operation names mapped in CAPABILITIES. | Execution evidence does not qualify every biological application. |

## NMR methods and analytical cases

CHESPA uses weighted proton/nitrogen shift vectors from a common reference.
It retains the signed fractional projection and its direction; excursions beyond
the reference interval are not clamped. The default nitrogen weight is 0.2 and
the reference displacement must exceed 0.05 ppm. These reproduce the original
method's choices and are configurable, not general error estimates. A zero
perturbation has a zero projection and an undefined angle. Missing assignments
and unresolved reference shifts have no inferred population.
[Original CHESPA paper](https://doi.org/10.1016/j.bpj.2011.12.030).

The implemented CHESCA stage uses H + 0.2 N shifts, a common complete
perturbation panel and an absolute correlation cutoff (default 0.98). It keeps
negative correlations and excludes incomplete or constant residue profiles with
reasons. A single-linkage cluster can contain an endpoint pair below the cutoff.
Leave-one-condition values expose influential perturbations; they are not
independent replicas or confidence intervals. Correlation clusters still need
functional discrimination between binding and activation. The original paper's
SVD and state-clustering analyses remain separate pending work.
[Original CHESCA paper](https://doi.org/10.1073/pnas.1017311108).

The [analytical replay](../examples/compare_nmr_model_controls.py) supplies exact
shifts and assignments. Its half-axis movement gives X=0.5 and cos(theta)=1;
an opposite off-axis movement gives X=-2 and a 1 ppm perpendicular component.
The correlation control links opposite signed profiles, while constant and
missing profiles remain excluded. The tests additionally check a three-residue
single-linkage chain and a perturbation whose removal destroys the variance.
These are numerical controls; no EPAC raw NMR dataset was acquired or reconstructed
from a figure. [Regression cases](../tests/test_nmr_model_discrimination.py).

## HCN4: diagnose the observed failure

The [HCN4 replay](../examples/compare_hcn4_population_cycle.py) retains R17's
[factual inputs and assumptions](validation/sequential_validation/hcn4-inputs.json).
The three-population forecast is unchanged: gamma=9.598962 versus the observed
19.584821. A new, explicitly retrospective branch uses the fourth response to
calculate state-specific gamma values of 1.404285 and 23.647066. Weighted
contributions of 13.094229 and 6.490592 reconstruct the observed total.
This agrees with the original Table S1 point values under the authors' common
calibration and assumed apo population of 0.99. It does not independently verify
those assumptions. The two state-specific factors are not population fractions.
[Original study](https://doi.org/10.1016/j.bpj.2020.07.038).

The public diagnosis requires exact ordered state identities and keeps a state
with no three-ligand support unresolved if the fourth ligand occupies it.
Changing the fourth response changes this diagnosis while leaving the forecast
unchanged. No BindingMT affinity engine or LandscapeMT state estimator is duplicated.

## Paired epistasis and LacI eligibility

The operation evaluates the chosen response scale in each complete mutant cycle
and bootstraps entire independent experimental blocks. It never separates WT
from its paired mutant responses. Shared offsets cancel in the analytical case:
three blocks offset by +100, -100 and +1000 all yield epistasis 2 and the exact
27-resample interval [2, 2]. A missing arm withholds the aggregate, one block has
no bootstrap interval, and Monte Carlo draws are seeded when exact enumeration
exceeds the declared budget. Independent block identity and unreused controls
require an explicit declaration; distinct IDs alone do not establish independence.
[Epistasis reference](https://doi.org/10.1371/journal.pcbi.1004771) ·
[Bootstrap reference](https://doi.org/10.1214/aos/1176344552).

The [LacI metadata check](../examples/check_laci_cycle_blocks.py) freezes O2,
260 repressors, 0/1000 micromolar IPTG, all two-substitution constructs and an
exact acquisition date shared by all four constructs. It reads no fold-change
values. All nine cycles fail that eligibility rule. Their per-construct dates
are retained in the receipt. This is not a finding of zero epistasis; pairing
unrelated dates or reusing WT would change the estimand and uncertainty model.
[Data study](https://doi.org/10.1073/pnas.1907869116) ·
[Archived data](https://doi.org/10.5281/zenodo.2721798).

## Dependent experiments and forecast quality

The two-step planner consumes an existing finite-hypothesis plan and an explicit
joint table for every pair of measurements. Marginals and zero support must
agree with the original model. It maximizes expected information, stops when
no information remains and chooses the second measurement after observing the
first. It assumes measurements do not alter one another's responses. Pairwise
tables suffice for this horizon but do not certify a globally consistent model
for three or more measurements. [Information criterion](https://doi.org/10.1214/aoms/1177728069).

An XOR-like analytical reporter pair is uninformative individually but gives
one bit jointly at cost two. The one-step planner selects neither; the new
planner chooses A then B. With budget one it selects neither. Another control
selects B or C depending on A's observed outcome. Explicitly independent tables
remove the first example's gain; independence is never manufactured by multiplying
marginals. Joint-table cells have an explicit work budget.

Forecast assessment scores realized experimental outcomes, not an unobserved
mechanism label. Its original multiclass Brier convention sums squared errors
over outcomes and ranges from 0 to 2; it is twice the common binary convention.
A (0.5, 0.5) forecast against a realized first outcome scores 0.5. A correct
certain baseline scores zero, so gain is -0.5. A confident wrong prediction
scores 2 and retains the outside-model-support flag. Cohorts must share question
and outcome semantics. No confidence interval or reliability diagram is inferred.
[Original Brier reference](https://journals.ametsoc.org/doi/10.1175/1520-0493%281950%29078%3C0001%3AVOFEIT%3E2.0.CO%3B2).

## Shared-calibration assembly contrast

Two conditions share each state's activity interval, while their normalized
fraction constraints remain separate. For each activity-box vertex, optimize
the two fraction simplexes and subtract their activities. The resulting extrema
are sharp for the stated box constraints: the maximum is a convex piecewise-linear
function of activity, and the minimum is concave, so extrema occur at vertices.
The implementation enumerates only varying activity intervals and reports
`over_budget` rather than silently approximating an oversized problem.

Identical fixed fractions give [0, 0] even when shared activities are unknown.
Moving monomer/dimer fractions from (0.25, 0.75) to (0.5, 0.5), with activities
[1, 3] and [5, 8], yields [-1.75, -0.5]. Witnesses retain both distributions and
the common calibration. Unknown activities only cancel when their fractions are
forced equal; other missing activity remains unresolved. These are conditional
ranges, not statistical confidence intervals or a fitted assembly model.

## Provider gates and next work

PFK stage evidence replaces an unattributed timeout: native fpocket4 returns
82 pockets after 49.755 seconds; ENM construction takes 0.068 seconds for 1,275
C-alpha nodes. Dense mode solving starts at 55.688 seconds and the complete
process ends at 60.06 seconds with exit 124 and 631,044 KiB peak RSS. There is
no complete mechanical ranking. The journal and launch source hashes are
retained; the bottleneck within fpocket4 itself is not diagnosed. No provider
implementation or frozen benchmark threshold was changed.

LandscapeMT remains clean at `3807806f00b53fb2769acdbf1f404b8888c08d15` and
uninstalled in the shared profile. Correctly adding its flat source root reaches
the existing eager `benchlab` import, which fails on absent `_rust`. No equilibrium
operation ran. The prior lazy-import proposal remains with its owner; no consumer
shim, mock or unallocated native build was used to claim receiving.

Next work should prioritize an accessible assigned NMR perturbation panel and
independent functional labels, complete paired mutant-cycle controls, calibrated
experimental likelihoods, matched assembly activity and provider receiving.
The SVD/functional CHESCA stage is explicitly open. Eligible CARDS trajectories,
phylogenetic validation and independent prospective linkage cases from R17 also
remain open. [Execution receipt](validation/nmr_model_discrimination/README.md).

## Reproduce and credit

Use the existing shared environment, an owned output directory and the bounded
commands in the receipt. All seven new operations use the standard-library core;
Ackredit remains optional. The example bibliography captures executed methods;
HCN4 additionally records its primary data source. LacI metadata eligibility is
not an executed epistasis analysis and earns no epistasis/bootstrap method credit.
Real Ackredit-session tests verify branch isolation, repeated calls and unresolved
NMR/single-block branches. [Credit contract](scientific_credit.md).
