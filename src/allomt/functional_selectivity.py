"""Evaluate functional selectivity across declared assay contexts."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from typing import Literal

from .functional_design import (
    FunctionalCandidateDecision,
    FunctionalDesignObjective,
    _candidate_decision,
    _criterion_range,
    _dose_comparisons,
    _observed_effect,
    _Reason,
    _selection_status,
    _Status,
    _threshold_decision,
)
from .functional_dose_profile import (
    FunctionalDoseComparison,
    FunctionalDoseProfile,
    _concentration,
)
from .functional_modulation import FunctionalChange, _difference, _text


@dataclass(frozen=True)
class FunctionalContext:
    """One objective and its optional identifier for a common response calibration."""

    objective: FunctionalDesignObjective
    normalization_id: str | None = None

    def __post_init__(self):
        if not isinstance(self.objective, FunctionalDesignObjective):
            raise TypeError("a context must contain a FunctionalDesignObjective")
        if self.normalization_id is not None:
            _text(self.normalization_id, "normalization ID")


@dataclass(frozen=True)
class FunctionalSelectivityCriterion:
    """Require a range for preferred minus comparison modulation at matched dosing."""

    preferred_context: str
    comparison_context: str
    preferred_probe_concentration: float
    comparison_probe_concentration: float
    intervention_concentration: float
    minimum: float | None = None
    maximum: float | None = None

    def __post_init__(self):
        _text(self.preferred_context, "preferred context")
        _text(self.comparison_context, "comparison context")
        if self.preferred_context == self.comparison_context:
            raise ValueError("a selectivity criterion requires different contexts")
        for field in (
            "preferred_probe_concentration",
            "comparison_probe_concentration",
            "intervention_concentration",
        ):
            concentration = _concentration(
                getattr(self, field),
                field.removesuffix("_concentration").replace("_", " "),
            )
            if concentration == 0:
                raise ValueError("selectivity criteria require positive concentrations")
            object.__setattr__(self, field, concentration)
        minimum, maximum = _criterion_range(self.minimum, self.maximum)
        object.__setattr__(self, "minimum", minimum)
        object.__setattr__(self, "maximum", maximum)


@dataclass(frozen=True)
class FunctionalSelectivityContrastDecision:
    """Signed modulation difference with its two source comparisons and status."""

    criterion: FunctionalSelectivityCriterion
    status: _Status
    reason: _Reason | Literal["missing_context"]
    preferred: FunctionalDoseComparison | None
    comparison: FunctionalDoseComparison | None
    change: FunctionalChange | None = None

    @property
    def missing_conditions(self) -> dict[str, tuple[str, ...]]:
        """Return the missing modulation observations by available context."""
        return {
            name: point.missing_conditions
            for name, point in (
                (self.criterion.preferred_context, self.preferred),
                (self.criterion.comparison_context, self.comparison),
            )
            if point is not None and point.missing_conditions
        }


@dataclass(frozen=True)
class FunctionalSelectivityDecision:
    """One candidate's outcomes in the required contexts and optional contrasts."""

    candidate_id: str
    status: _Status
    contexts: dict[str, FunctionalCandidateDecision | None]
    contrasts: tuple[FunctionalSelectivityContrastDecision, ...]

    @property
    def missing_contexts(self) -> tuple[str, ...]:
        """Return the required context labels lacking a candidate profile."""
        return tuple(name for name, result in self.contexts.items() if result is None)


@dataclass(frozen=True)
class FunctionalSelectivitySelection:
    """Candidate decisions on declared context objectives and selectivity criteria."""

    contexts: dict[str, FunctionalContext]
    criteria: tuple[FunctionalSelectivityCriterion, ...]
    decisions: tuple[FunctionalSelectivityDecision, ...]

    @property
    def selected(self) -> tuple[str, ...]:
        """Return candidates that meet all required criteria."""
        return tuple(
            row.candidate_id for row in self.decisions if row.status == "meets"
        )


def _contrast_unit(criterion, contexts):
    if not isinstance(criterion, FunctionalSelectivityCriterion):
        raise TypeError(
            "contrast criteria must be FunctionalSelectivityCriterion records"
        )
    preferred = contexts.get(criterion.preferred_context)
    comparison = contexts.get(criterion.comparison_context)
    if preferred is None or comparison is None:
        raise ValueError("a selectivity criterion refers to an undeclared context")
    first, second = preferred.objective, comparison.objective
    if (
        preferred.normalization_id is None
        or preferred.normalization_id != comparison.normalization_id
        or first.endpoint != second.endpoint
        or first.unit != second.unit
    ):
        raise ValueError(
            "a cross-context contrast requires a common calibrated response scale"
        )
    if first.concentration_unit != second.concentration_unit:
        raise ValueError(
            "a cross-context contrast requires a common concentration unit"
        )
    return first.unit


def _contrast_decision(criterion, pairs_by_context, unit):
    first = pairs_by_context.get(criterion.preferred_context)
    second = pairs_by_context.get(criterion.comparison_context)
    intervention = criterion.intervention_concentration
    preferred = (
        None
        if first is None
        else first.get((criterion.preferred_probe_concentration, intervention))
    )
    comparison = (
        None
        if second is None
        else second.get((criterion.comparison_probe_concentration, intervention))
    )
    if preferred is None or comparison is None:
        reason = (
            "missing_context"
            if first is None or second is None
            else "missing_dose_pair"
        )
        return FunctionalSelectivityContrastDecision(
            criterion, "unresolved", reason, preferred, comparison
        )
    preferred_effect, preferred_missing = _observed_effect(
        preferred, "modulation", unit
    )
    comparison_effect, comparison_missing = _observed_effect(
        comparison, "modulation", unit
    )
    change = _difference(preferred_effect, comparison_effect)
    if change is None:
        reason = (
            "missing_conditions"
            if preferred_missing or comparison_missing
            else "missing_paired_experiments"
        )
        return FunctionalSelectivityContrastDecision(
            criterion, "unresolved", reason, preferred, comparison
        )
    status, reason = _threshold_decision(criterion, change)
    return FunctionalSelectivityContrastDecision(
        criterion, status, reason, preferred, comparison, change
    )


def select_functional_candidates_across_contexts(
    profiles: Mapping[str, Mapping[str, FunctionalDoseProfile]],
    *,
    contexts: Mapping[str, FunctionalContext],
    selectivity_criteria: Iterable[FunctionalSelectivityCriterion] = (),
) -> FunctionalSelectivitySelection:
    """Evaluate candidate dose profiles by context and optional signed contrasts.

    Provide at least two context objectives. Map each candidate ID to its
    available context profiles. Profiles for one candidate must identify the
    same intervention. Each context uses its own required assay and units.
    An absent profile makes that context unresolved.

    Optional contrast criteria subtract comparison modulation from preferred
    modulation at the two exact probe concentrations and the same intervention
    concentration. Both contexts must declare a shared calibration identifier,
    endpoint, response unit and concentration unit. The identifier asserts
    a physically common scale, including any normalization reference.
    The contrast interval follows conservative interval subtraction. Supply
    jointly enclosing bounds for simultaneous interpretation.

    A candidate meets the objective when every context and contrast meets its
    requirements. A definite failure anywhere fails the candidate. All
    remaining outcomes are unresolved. Evidence is retained for every context.
    """
    contexts = dict(contexts)
    if len(contexts) < 2:
        raise ValueError("declare at least two functional contexts")
    for name, context in contexts.items():
        _text(name, "context label")
        if not isinstance(context, FunctionalContext):
            raise TypeError("contexts must contain FunctionalContext records")
    criteria = tuple(selectivity_criteria)
    units = tuple(_contrast_unit(criterion, contexts) for criterion in criteria)

    decisions = []
    for candidate_id, candidate_profiles in profiles.items():
        _text(candidate_id, "candidate ID")
        context_results = dict.fromkeys(contexts)
        pairs_by_context, interventions = {}, set()
        for name, profile in candidate_profiles.items():
            if name not in contexts:
                raise ValueError(
                    f"candidate {candidate_id!r} has undeclared context {name!r}"
                )
            objective = contexts[name].objective
            pairs = _dose_comparisons(candidate_id, profile, objective)
            pairs_by_context[name] = pairs
            interventions.add(profile.assay.intervention)
            context_results[name] = _candidate_decision(
                candidate_id, profile.assay, objective, pairs
            )
        if len(interventions) > 1:
            raise ValueError(
                f"candidate {candidate_id!r} must identify the same intervention across contexts"
            )
        contrasts = tuple(
            _contrast_decision(criterion, pairs_by_context, unit)
            for criterion, unit in zip(criteria, units, strict=True)
        )
        statuses = [
            "unresolved" if result is None else result.status
            for result in context_results.values()
        ]
        statuses.extend(row.status for row in contrasts)
        decisions.append(
            FunctionalSelectivityDecision(
                candidate_id, _selection_status(statuses), context_results, contrasts
            )
        )
    return FunctionalSelectivitySelection(contexts, criteria, tuple(decisions))
