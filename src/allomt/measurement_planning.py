"""Plan measurements for unresolved allosteric decisions at tested exposures."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from fractions import Fraction
from typing import Literal

from .allosteric_selection import AllostericCandidateSelection
from .assembly_distributions import _exposure_history
from .assembly_function import AssemblyFunctionAssessment
from .assembly_selection import (
    AssemblyCandidateSelection,
    AssemblyDesignCriterion,
    AssemblyDesignObjective,
)
from .conformational_design import EvidenceMatch
from .conformational_selection import (
    ConformationalDesignCriterion,
    ConformationalDesignObjective,
)
from .dose_selectivity import AllostericDoseSelection, FixedProbeResponseObjective
from .functional_design import (
    FunctionalDesignCriterion,
    FunctionalDesignObjective,
    _selection_status,
    _Status,
)
from .functional_modulation import FunctionalChange, FunctionalReadout, _finite, _text
from .functional_selectivity import FunctionalContext, FunctionalSelectivityCriterion
from .thermodynamic_coupling import ThermodynamicQuantity

_Selection = (
    AllostericCandidateSelection | AllostericDoseSelection | AssemblyCandidateSelection
)
_Objective = (
    FunctionalDesignObjective
    | FixedProbeResponseObjective
    | ConformationalDesignObjective
    | tuple[FunctionalContext, FunctionalContext]
    | AssemblyDesignObjective
)
_Criterion = (
    FunctionalDesignCriterion
    | ConformationalDesignCriterion
    | FunctionalSelectivityCriterion
    | AssemblyDesignCriterion
)
_Arm = Literal["reference", "treated"]
_ARMS = ("reference", "treated")
_RequestKind = Literal[
    "assembly_comparison",
    "assembly_fraction",
    "assembly_distribution",
    "functional_readout",
    "assembly_activity",
]


@dataclass(frozen=True)
class MeasurementExposure:
    """One unresolved decision for a compound and evaluated modulator concentration."""

    candidate_id: str
    concentration: float
    concentration_unit: str


@dataclass(frozen=True)
class AssemblyMeasurementExposure:
    """A candidate and both exact ordered exposure histories."""

    candidate_id: str
    reference_exposures: tuple[str, ...]
    treated_exposures: tuple[str, ...]

    def __post_init__(self):
        _text(self.candidate_id, "candidate ID")
        for field in ("reference_exposures", "treated_exposures"):
            object.__setattr__(self, field, _exposure_history(getattr(self, field)))


_Exposure = MeasurementExposure | AssemblyMeasurementExposure


@dataclass(frozen=True)
class MeasurementGap:
    """The declared comparison and its outstanding evidence at one exposure."""

    exposure: _Exposure
    context_label: str
    objective: _Objective
    criterion: _Criterion | None
    reason: str
    observation: FunctionalChange | FunctionalReadout | ThermodynamicQuantity | None = (
        None
    )
    matches: tuple[tuple[str, EvidenceMatch], ...] = ()
    missing_conditions: tuple[tuple[str, tuple[str, ...]], ...] = ()


@dataclass(frozen=True)
class AssemblyMeasurementRequest:
    """Evidence to obtain under the gap's histories, context and threshold."""

    kind: _RequestKind
    arms: tuple[_Arm, ...] = ()
    assembly_ids: tuple[str, ...] = ()


@dataclass(frozen=True, kw_only=True)
class AssemblyMeasurementGap(MeasurementGap):
    """An unresolved assembly decision with its required observations."""

    requests: tuple[AssemblyMeasurementRequest, ...]


def _assay_gaps(exposure, label, objective, decision, match):
    if decision is None:
        reason = (
            "incompatible_evidence"
            if match.status == "incompatible"
            else "missing_evidence"
        )
        criteria = (
            (None,)
            if isinstance(objective, FixedProbeResponseObjective)
            else (
                row
                for row in objective.criteria
                if not isinstance(row, FunctionalDesignCriterion)
                or row.intervention_concentration == exposure.concentration
            )
        )
        return tuple(
            MeasurementGap(
                exposure, label, objective, criterion, reason, matches=((label, match),)
            )
            for criterion in criteria
        )
    if isinstance(objective, FixedProbeResponseObjective):
        if decision.status != "unresolved":
            return ()
        return (
            MeasurementGap(
                exposure, label, objective, None, decision.reason, decision.observation
            ),
        )
    return tuple(
        MeasurementGap(
            exposure,
            label,
            objective,
            row.criterion,
            row.reason,
            observation=row.change,
            missing_conditions=((label, row.missing_conditions),)
            if row.missing_conditions
            else (),
        )
        for row in decision.criteria
        if row.status == "unresolved"
    )


def _joint_gaps(exposure, decision, objective):
    return (
        *_assay_gaps(
            exposure,
            "functional",
            objective.functional,
            decision.functional,
            decision.functional_match,
        ),
        *_state_gaps(exposure, "conformational", objective.conformational, decision),
    )


def _state_gaps(exposure, label, objective, decision):
    conformational = decision.conformational
    if conformational is None:
        return _assay_gaps(
            exposure, label, objective, None, decision.conformational_match
        )
    return tuple(
        MeasurementGap(
            exposure, label, objective, row.criterion, row.reason, row.change
        )
        for row in conformational.criteria
        if row.status == "unresolved"
    )


def _contrast_gap(exposure, candidate, row, objective):
    criterion = row.criterion
    preferred, comparison = criterion.preferred_context, criterion.comparison_context
    return MeasurementGap(
        exposure,
        "functional contrast",
        (objective.contexts[preferred], objective.contexts[comparison]),
        criterion,
        row.reason,
        row.change,
        matches=tuple(
            (name, candidate.matches[name])
            for name in (preferred, comparison)
            if candidate.matches[name].status != "compatible"
        ),
        missing_conditions=tuple(row.missing_conditions.items()),
    )


def _dose_gaps(selection):
    objective = selection.objective
    for candidate in selection.candidates:
        for dose in candidate.doses:
            if dose.status != "unresolved":
                continue
            exposure = MeasurementExposure(
                candidate.candidate_id, dose.concentration, objective.concentration_unit
            )
            for label, row in dose.contexts.items():
                context = objective.contexts[label]
                if isinstance(context, FunctionalContext):
                    context = context.objective
                yield from _assay_gaps(
                    exposure, label, context, row, candidate.matches[label]
                )
            for row in dose.contrasts:
                if row.status == "unresolved":
                    yield _contrast_gap(exposure, candidate, row, objective)
            if dose.joint_target is not None:
                yield from _state_gaps(
                    exposure,
                    objective.target_context,
                    objective.target_states[dose.concentration],
                    dose.joint_target,
                )


def _needs_observation(observation, refine):
    if observation is None or observation.bounds is None:
        return True
    lower, upper = observation.bounds
    return refine and lower != upper


def _distribution_arms(assembly, refine):
    arms = []
    for arm in _ARMS:
        row = getattr(assembly, arm, None)
        if (
            row is None
            or row.missing_assemblies
            or row.unreported_fraction
            or any(_needs_observation(item.estimate, refine) for item in row.fractions)
        ):
            arms.append(arm)
    return tuple(arms)


def _fraction_request(assembly, criterion, refine):
    potential = ("treated",) if criterion.measure == "fraction" else _ARMS
    arms = []
    for arm in potential:
        distribution = getattr(assembly, arm, None)
        fractions = () if distribution is None else distribution.fractions
        estimate = next(
            (
                item.estimate
                for item in fractions
                if item.assembly_id == criterion.assembly_id
            ),
            None,
        )
        if _needs_observation(estimate, refine):
            arms.append(arm)
    return AssemblyMeasurementRequest(
        "assembly_fraction", tuple(arms), (criterion.assembly_id,)
    )


def _functional_arms(assessment, context, exposure, refine):
    observed = None if assessment is None else assessment.observed
    if observed is None or observed.context != context:
        return _ARMS
    return tuple(
        arm
        for arm in _ARMS
        if getattr(observed, f"{arm}_exposures")
        != getattr(exposure, f"{arm}_exposures")
        or _needs_observation(getattr(observed, arm), refine)
    )


def _activity_request(assembly, assessment, objective, refine):
    states = (
        objective.context.states
        if assembly is None
        else tuple(
            row.state
            for row in assembly.shifts
            if row.change is None or row.change.bounds != (0.0, 0.0)
        )
    )
    model = None if assessment is None else assessment.model
    needs_model = (
        model is None
        or model.context != objective.functional_context
        or assessment.model_match.status == "incompatible"
    )
    activities = {} if needs_model else dict(model.activities)
    ids = tuple(
        state.assembly_id
        for state in states
        if _needs_observation(activities.get(state), refine)
    )
    if not ids and not needs_model:
        return None
    return AssemblyMeasurementRequest("assembly_activity", assembly_ids=ids)


def _assembly_requests(objective, exposure, row, criterion, assessment):
    assembly = assessment.assembly if assessment is not None else row.candidate.evidence
    if row.evidence_match.status != "compatible":
        assembly = None
    refine = criterion.reason == "overlaps_required_range"
    measure = criterion.criterion.measure
    if measure in ("fraction", "shift"):
        return "assembly", (_fraction_request(assembly, criterion.criterion, refine),)
    if measure == "total_variation":
        return "assembly", (
            AssemblyMeasurementRequest(
                "assembly_distribution", _distribution_arms(assembly, refine)
            ),
        )
    function_arms = _functional_arms(
        assessment, objective.functional_context, exposure, refine
    )
    requests = []
    if measure == "residual":
        distribution_arms = _distribution_arms(assembly, refine)
        if distribution_arms:
            requests.append(
                AssemblyMeasurementRequest("assembly_distribution", distribution_arms)
            )
        activity = _activity_request(assembly, assessment, objective, refine)
        if activity is not None:
            requests.append(activity)
    elif assembly is None:
        requests.append(AssemblyMeasurementRequest("assembly_comparison", _ARMS))
    if function_arms:
        requests.append(AssemblyMeasurementRequest("functional_readout", function_arms))
    return "functional" if measure == "observed_change" else "assembly model", tuple(
        requests
    )


def _assembly_gaps(selection):
    objective = selection.objective
    for row in selection.decisions:
        if row.status != "unresolved":
            continue
        candidate = row.candidate
        exposure = AssemblyMeasurementExposure(
            candidate.candidate_id,
            objective.reference_exposures,
            candidate.treated_exposures,
        )
        evidence = candidate.evidence
        assessment = (
            evidence if isinstance(evidence, AssemblyFunctionAssessment) else None
        )
        matches = (("assembly", row.evidence_match),)
        if assessment is not None:
            matches += (
                ("functional", assessment.functional_match),
                ("assembly model", assessment.model_match),
            )
        for criterion in row.criteria:
            if criterion.status == "unresolved":
                label, requests = _assembly_requests(
                    objective, exposure, row, criterion, assessment
                )
                yield AssemblyMeasurementGap(
                    exposure,
                    label,
                    objective,
                    criterion.criterion,
                    criterion.reason,
                    observation=criterion.estimate,
                    matches=matches,
                    requests=requests,
                )


def identify_measurement_gaps(selection: _Selection) -> tuple[MeasurementGap, ...]:
    """Identify outstanding requirements for each unresolved candidate exposure.

    Inspect a joint selection, dose selectivity or assembly report. Keep the
    original objective, criterion, diagnostic and observed interval where
    available. Required contexts missing from a selection contribute gaps at
    the evaluated exposure. A joint target inside a dose study contributes its
    distinct conformational gaps. Assembly gaps also identify requested
    observations at exact ordered histories. Results follow decision order.
    """
    if isinstance(selection, AssemblyCandidateSelection):
        return tuple(_assembly_gaps(selection))
    if isinstance(selection, AllostericDoseSelection):
        return tuple(dict.fromkeys(_dose_gaps(selection)))
    if isinstance(selection, AllostericCandidateSelection):
        objective = selection.objective
        return tuple(
            gap
            for row in selection.decisions
            if row.status == "unresolved"
            for gap in _joint_gaps(
                MeasurementExposure(
                    row.candidate_id,
                    objective.dose_pair[1],
                    objective.functional.concentration_unit,
                ),
                row,
                objective,
            )
        )
    raise TypeError("supply a joint candidate, dose selectivity or assembly report")


def _cost(value, label):
    amount = _finite(value, label)
    if amount < 0:
        raise ValueError(f"{label} must be nonnegative")
    return amount


@dataclass(frozen=True)
class MeasurementProposal:
    """One costed measurement or protocol able to address the listed requirements."""

    measurement_id: str
    description: str
    cost: float
    cost_unit: str
    gaps: tuple[MeasurementGap, ...]

    def __post_init__(self):
        _text(self.measurement_id, "measurement ID")
        _text(self.description, "measurement description")
        _text(self.cost_unit, "cost unit")
        object.__setattr__(self, "cost", _cost(self.cost, "measurement cost"))
        gaps = tuple(self.gaps)
        if not gaps or any(not isinstance(gap, MeasurementGap) for gap in gaps):
            raise ValueError("a measurement must address at least one MeasurementGap")
        if len(gaps) != len(set(gaps)):
            raise ValueError("use distinct gaps in a measurement proposal")
        object.__setattr__(self, "gaps", gaps)


@dataclass(frozen=True)
class MeasurementExposurePlan:
    """The covered and remaining requirements for one unresolved exposure."""

    exposure: _Exposure
    covered: tuple[MeasurementGap, ...]
    remaining: tuple[MeasurementGap, ...]

    @property
    def confirmation_covered(self) -> bool:
        """The plan can test every outstanding requirement for confirmation."""
        return not self.remaining

    @property
    def rejection_covered(self) -> bool:
        """A failure among the planned requirements would reject the exposure."""
        return bool(self.covered)


@dataclass(frozen=True)
class MeasurementPlan:
    """One budgeted set of measurements with its per-exposure coverage."""

    budget: float
    cost_unit: str
    cost: float
    selected: tuple[MeasurementProposal, ...]
    exposures: tuple[MeasurementExposurePlan, ...]

    def assess_outcomes(
        self, outcomes: Mapping[MeasurementGap, _Status]
    ) -> dict[_Exposure, _Status]:
        """Preview decisions for caller-supplied criterion outcomes of planned work.

        Apply the existing conjunction rule. A definite failure rejects the
        exposure. Confirmation requires a pass for all outstanding criteria.
        An omitted outcome or remaining requirement stays unresolved.
        """
        covered = {gap for row in self.exposures for gap in row.covered}
        if outcomes.keys() - covered:
            raise ValueError("outcomes must address the selected measurement gaps")
        if any(
            value not in ("meets", "fails", "unresolved") for value in outcomes.values()
        ):
            raise ValueError("outcomes must be meets, fails or unresolved")
        return {
            row.exposure: _selection_status(
                outcomes.get(gap, "unresolved")
                for gap in (*row.covered, *row.remaining)
            )
            for row in self.exposures
        }


def _best_coverage(proposals, budget, required):
    # Equal coverage from a cheaper portfolio leaves at least the same choices
    # for every subsequent measurement.
    states = {frozenset(): (Fraction(0), 0, ())}
    for index, proposal in enumerate(proposals):
        cost = Fraction(str(proposal.cost))
        gaps = frozenset(proposal.gaps)
        for covered, (total, count, chosen) in tuple(states.items()):
            new_cost = total + cost
            combined = covered | gaps
            if new_cost > budget or combined == covered:
                continue
            next_plan = (new_cost, count + 1, (*chosen, index))
            prior = states.get(combined)
            if prior is None or next_plan < prior:
                states[combined] = next_plan
    covered, (cost, _, chosen) = min(
        states.items(),
        key=lambda entry: (
            -sum(group <= entry[0] for group in required),
            -len(entry[0]),
            *entry[1],
        ),
    )
    return covered, cost, tuple(proposals[index] for index in chosen)


def plan_measurements(
    selection: _Selection,
    *,
    proposals: Iterable[MeasurementProposal],
    budget: float,
    cost_unit: str,
) -> MeasurementPlan:
    """Choose a portfolio of declared measurements under a shared cost bound.

    Maximize the number of unresolved exposures with every requirement covered,
    then the number of distinct gaps covered. Prefer lower cost, fewer
    measurements and earlier supplied proposals to break ties. Compare decimal
    costs exactly. A shared action addressing several gaps is charged once.

    Proposals reference the current report's gaps. Supply a proposal covering
    the evidence required to reassess each referenced criterion. The result
    describes coverage and conditional decisions for the supplied designs.
    The exact search retains the cheapest portfolio per reachable gap subset
    and is intended for focused panels of proposed measurements.
    """
    _text(cost_unit, "cost unit")
    budget = _cost(budget, "budget")
    available = identify_measurement_gaps(selection)
    valid = set(available)
    proposals = tuple(proposals)
    ids = set()
    for proposal in proposals:
        if not isinstance(proposal, MeasurementProposal):
            raise TypeError("supply MeasurementProposal records")
        if proposal.measurement_id in ids:
            raise ValueError("measurement IDs must be unique")
        if proposal.cost_unit != cost_unit:
            raise ValueError("each measurement must use the budget's cost unit")
        if not valid.issuperset(proposal.gaps):
            raise ValueError(
                "measurement proposals must address current unresolved gaps"
            )
        ids.add(proposal.measurement_id)

    by_exposure = {}
    for gap in available:
        by_exposure.setdefault(gap.exposure, []).append(gap)
    covered, cost, selected = _best_coverage(
        proposals,
        Fraction(str(budget)),
        tuple(frozenset(gaps) for gaps in by_exposure.values()),
    )
    exposures = tuple(
        MeasurementExposurePlan(
            exposure,
            tuple(gap for gap in gaps if gap in covered),
            tuple(gap for gap in gaps if gap not in covered),
        )
        for exposure, gaps in by_exposure.items()
    )
    return MeasurementPlan(budget, cost_unit, float(cost), selected, exposures)
