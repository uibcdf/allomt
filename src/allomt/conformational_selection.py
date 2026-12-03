"""Select candidates against explicit population and conformational kinetic goals."""

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Literal

from .conformational_design import ConformationalDesignEvidence, KineticDesignEvidence
from .functional_design import (
    _criterion_range,
    _selection_status,
    _Status,
    _threshold_decision,
)
from .functional_modulation import _text
from .state_kinetics import _UNITS as _KINETIC_UNITS
from .state_kinetics import StateKineticContext
from .state_population import _POPULATION_UNIT, StatePopulationContext
from .thermodynamic_coupling import ThermodynamicQuantity

_Evidence = ConformationalDesignEvidence | KineticDesignEvidence
_CriterionReason = Literal[
    "within_required_range",
    "outside_required_range",
    "overlaps_required_range",
    "missing_bounds",
    "incompatible_population_context",
    "missing_population_contrast",
    "missing_kinetic_comparison",
    "ambiguous_kinetic_comparison",
    "incompatible_kinetic_evidence",
    "incomplete_kinetic_evidence",
]


@dataclass(frozen=True)
class ConformationalDesignCriterion:
    """An inclusive range for a population shift or one exact kinetic contrast."""

    unit: str
    minimum: float | None = None
    maximum: float | None = None
    kinetic_context: StateKineticContext | None = None

    def __post_init__(self):
        context = self.kinetic_context
        unit = _POPULATION_UNIT
        if context is not None:
            if not isinstance(context, StateKineticContext):
                raise TypeError("kinetic criteria require a StateKineticContext")
            unit = _KINETIC_UNITS[context.endpoint]
        if self.unit != unit:
            raise ValueError(f"criterion thresholds must use {unit}")
        minimum, maximum = _criterion_range(self.minimum, self.maximum)
        if context is None and any(
            value is not None and abs(value) > 1 for value in (minimum, maximum)
        ):
            raise ValueError("population change thresholds must lie in [-1, 1]")
        object.__setattr__(self, "minimum", minimum)
        object.__setattr__(self, "maximum", maximum)


@dataclass(frozen=True)
class ConformationalDesignObjective:
    """Required population or kinetic shifts for one declared design state."""

    context: StatePopulationContext
    criteria: tuple[ConformationalDesignCriterion, ...]

    def __post_init__(self):
        if not isinstance(self.context, StatePopulationContext):
            raise TypeError(
                "conformational objectives require a StatePopulationContext"
            )
        criteria = tuple(self.criteria)
        if not criteria or any(
            not isinstance(item, ConformationalDesignCriterion) for item in criteria
        ):
            raise ValueError("declare at least one ConformationalDesignCriterion")
        contexts = {item.kinetic_context for item in criteria}
        if len(criteria) != len(contexts):
            raise ValueError("declare one criterion per population or kinetic contrast")
        for context in contexts:
            if context is not None and self.context not in (
                context.origin,
                context.destination,
            ):
                raise ValueError(
                    "kinetic criteria must include the defined design state and conditions"
                )
        object.__setattr__(self, "criteria", criteria)


@dataclass(frozen=True)
class ConformationalCriterionDecision:
    """One required test together with its observed change, when available."""

    criterion: ConformationalDesignCriterion
    status: _Status
    reason: _CriterionReason
    change: ThermodynamicQuantity | None = None


@dataclass(frozen=True)
class ConformationalCandidateDecision:
    """One declared intervention with its complete evidence and outcomes."""

    candidate_id: str
    evidence: _Evidence
    status: _Status
    criteria: tuple[ConformationalCriterionDecision, ...]


@dataclass(frozen=True)
class ConformationalCandidateSelection:
    """Candidate decisions under one conformational design objective."""

    objective: ConformationalDesignObjective
    decisions: tuple[ConformationalCandidateDecision, ...]

    @property
    def selected(self) -> tuple[str, ...]:
        """Return the candidates whose intervals meet every criterion."""
        return tuple(
            row.candidate_id for row in self.decisions if row.status == "meets"
        )


def _decision(criterion, change, absent_reason):
    if change is None:
        return ConformationalCriterionDecision(criterion, "unresolved", absent_reason)
    if change.unit != criterion.unit:
        raise ValueError("evidence and criterion units must agree")
    status, reason = _threshold_decision(criterion, change)
    return ConformationalCriterionDecision(criterion, status, reason, change)


def _decide_criterion(criterion, population, kinetics):
    context = criterion.kinetic_context
    if context is None:
        return _decision(criterion, population.change, "missing_population_contrast")
    matches = tuple(row for row in kinetics if row.comparison.context == context)
    if not matches:
        return ConformationalCriterionDecision(
            criterion, "unresolved", "missing_kinetic_comparison"
        )
    if len(matches) > 1:
        return ConformationalCriterionDecision(
            criterion, "unresolved", "ambiguous_kinetic_comparison"
        )
    evidence = matches[0]
    if (
        evidence.match.status == "incompatible"
        or evidence.comparison.modulator != population.modulator
    ):
        return ConformationalCriterionDecision(
            criterion, "unresolved", "incompatible_kinetic_evidence"
        )
    if evidence.match.status != "compatible":
        return ConformationalCriterionDecision(
            criterion, "unresolved", "incomplete_kinetic_evidence"
        )
    return _decision(
        criterion, evidence.comparison.change, "incomplete_kinetic_evidence"
    )


def select_conformational_candidates(
    objective: ConformationalDesignObjective,
    *,
    candidates: Mapping[str, _Evidence],
) -> ConformationalCandidateSelection:
    """Select interventions whose whole change ranges meet the declared objective.

    Use the evidence's intervention identity as its candidate ID and preserve
    the declared exposure. Supply the same population context across candidates.
    Each kinetic criterion identifies one exact state or directed transition
    under that context. Population and kinetic criteria apply to the signed
    treated-minus-reference contrasts in their own units.

    An entire interval inside the required range meets the criterion. An
    entirely outside interval fails it. An overlap, missing bounds or
    incompatible or ambiguous evidence leaves it unresolved. A definite
    failure takes precedence across the required criteria, and selection
    requires every criterion to meet its range. Retain the original reports
    and decisions in candidate input order.
    """
    if not isinstance(objective, ConformationalDesignObjective):
        raise TypeError("selection requires a ConformationalDesignObjective")
    decisions = []
    for candidate_id, evidence in candidates.items():
        _text(candidate_id, "candidate ID")
        if isinstance(evidence, KineticDesignEvidence):
            population, kinetics = evidence.design.population, evidence.kinetics
        elif isinstance(evidence, ConformationalDesignEvidence):
            population, kinetics = evidence.population, ()
        else:
            raise TypeError("candidates require conformational design evidence")
        if candidate_id != population.modulator:
            raise ValueError("candidate ID must identify the population intervention")
        if population.context == objective.context:
            criteria = tuple(
                _decide_criterion(item, population, kinetics)
                for item in objective.criteria
            )
        else:
            criteria = tuple(
                ConformationalCriterionDecision(
                    item, "unresolved", "incompatible_population_context"
                )
                for item in objective.criteria
            )
        status = _selection_status(row.status for row in criteria)
        decisions.append(
            ConformationalCandidateDecision(candidate_id, evidence, status, criteria)
        )
    return ConformationalCandidateSelection(objective, tuple(decisions))
