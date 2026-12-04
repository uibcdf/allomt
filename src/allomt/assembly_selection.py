"""Select interventions against assembly and matched functional requirements."""

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Literal

from .assembly_distributions import (
    _UNIT,
    AssemblyDistributionComparison,
    AssemblyDistributionContext,
    _exposure_history,
    _same_context,
)
from .assembly_function import (
    AssemblyFunctionalContext,
    AssemblyFunctionAssessment,
    _functional_match,
)
from .conformational_design import EvidenceMatch, _match
from .functional_design import (
    _criterion_range,
    _selection_status,
    _Status,
    _threshold_decision,
)
from .functional_modulation import FunctionalChange, _text
from .thermodynamic_coupling import ThermodynamicQuantity

_Measure = Literal[
    "fraction", "shift", "total_variation", "observed_change", "residual"
]
_Evidence = AssemblyDistributionComparison | AssemblyFunctionAssessment
_Estimate = ThermodynamicQuantity | FunctionalChange
_STATE_MEASURES = ("fraction", "shift")
_ASSEMBLY_MEASURES = (*_STATE_MEASURES, "total_variation")
_FUNCTION_MEASURES = ("observed_change", "residual")


@dataclass(frozen=True)
class AssemblyDesignCriterion:
    """An inclusive range on one assembly or functional measure."""

    measure: _Measure
    unit: str
    minimum: float | None = None
    maximum: float | None = None
    assembly_id: str | None = None

    def __post_init__(self):
        if self.measure not in (*_ASSEMBLY_MEASURES, *_FUNCTION_MEASURES):
            raise ValueError("unsupported assembly design measure")
        _text(self.unit, "criterion unit")
        if self.measure in _STATE_MEASURES:
            _text(self.assembly_id, "criterion assembly ID")
        elif self.assembly_id is not None:
            raise ValueError("assembly IDs apply only to fraction and shift criteria")
        minimum, maximum = _criterion_range(self.minimum, self.maximum)
        if self.measure in _ASSEMBLY_MEASURES:
            if self.unit != _UNIT:
                raise ValueError(
                    "assembly criterion ranges must use dimensionless fractions"
                )
            lower = -1 if self.measure == "shift" else 0
            if any(
                value is not None and not lower <= value <= 1
                for value in (minimum, maximum)
            ):
                raise ValueError(
                    "assembly thresholds must lie within the measure's fraction range"
                )
        object.__setattr__(self, "minimum", minimum)
        object.__setattr__(self, "maximum", maximum)


@dataclass(frozen=True)
class AssemblyDesignObjective:
    """Required effects for a declared assembly context and reference history."""

    context: AssemblyDistributionContext
    reference_exposures: tuple[str, ...]
    criteria: tuple[AssemblyDesignCriterion, ...]
    functional_context: AssemblyFunctionalContext | None = None

    def __post_init__(self):
        if not isinstance(self.context, AssemblyDistributionContext):
            raise TypeError(
                "an assembly objective requires an AssemblyDistributionContext"
            )
        object.__setattr__(
            self, "reference_exposures", _exposure_history(self.reference_exposures)
        )
        criteria = tuple(self.criteria)
        if not criteria or any(
            not isinstance(item, AssemblyDesignCriterion) for item in criteria
        ):
            raise ValueError("declare at least one AssemblyDesignCriterion")
        keys = {(item.measure, item.assembly_id) for item in criteria}
        if len(keys) != len(criteria):
            raise ValueError("declare one range for each measure and assembly")
        states = {state.assembly_id for state in self.context.states}
        for item in criteria:
            if item.measure in _STATE_MEASURES and item.assembly_id not in states:
                raise ValueError(
                    "criterion assembly must be declared in the objective context"
                )
            if item.measure in _FUNCTION_MEASURES:
                self._validate_functional_criterion(item)
        object.__setattr__(self, "criteria", criteria)

    def _validate_functional_criterion(self, item):
        context = self.functional_context
        if not isinstance(context, AssemblyFunctionalContext):
            raise TypeError("functional criteria require an AssemblyFunctionalContext")
        if item.unit != context.unit:
            raise ValueError(
                "functional criteria must use the declared functional unit"
            )
        if (context.target, context.conditions) != (
            self.context.target,
            self.context.conditions,
        ):
            raise ValueError(
                "assembly and functional objectives require the same target and conditions"
            )
        if item.measure == "residual" and (context.basis, context.normalization) != (
            self.context.basis,
            self.context.normalization,
        ):
            raise ValueError(
                "residual criteria require a common physical fraction basis and normalization"
            )


@dataclass(frozen=True)
class AssemblyDesignCandidate:
    """One candidate identity and exact treated history, with optional evidence."""

    candidate_id: str
    treated_exposures: tuple[str, ...]
    evidence: _Evidence | None = None

    def __post_init__(self):
        _text(self.candidate_id, "candidate ID")
        object.__setattr__(
            self, "treated_exposures", _exposure_history(self.treated_exposures)
        )
        if self.evidence is not None and not isinstance(
            self.evidence, (AssemblyDistributionComparison, AssemblyFunctionAssessment)
        ):
            raise TypeError(
                "candidate evidence must be an assembly comparison or function assessment"
            )


@dataclass(frozen=True)
class AssemblyCriterionDecision:
    """A required range with its outcome and contributing estimate."""

    criterion: AssemblyDesignCriterion
    status: _Status
    reason: str
    estimate: _Estimate | None = None


@dataclass(frozen=True)
class AssemblyCandidateDecision:
    """One exact exposure and the individual criterion outcomes."""

    candidate: AssemblyDesignCandidate
    status: _Status
    evidence_match: EvidenceMatch
    criteria: tuple[AssemblyCriterionDecision, ...]


@dataclass(frozen=True)
class AssemblyCandidateSelection:
    """The objective and decisions in input order."""

    objective: AssemblyDesignObjective
    decisions: tuple[AssemblyCandidateDecision, ...]

    @property
    def selected(self) -> tuple[AssemblyDesignCandidate, ...]:
        """Return the exact candidate exposures that meet every criterion."""
        return tuple(row.candidate for row in self.decisions if row.status == "meets")


def _evidence_match(objective, candidate, assembly):
    if assembly is None:
        return EvidenceMatch("missing")
    return _match(
        {
            "assembly_context": True,
            "reference_exposures": objective.reference_exposures,
            "treated_exposures": candidate.treated_exposures,
        },
        {
            "assembly_context": _same_context(
                objective.context, assembly.reference.context
            ),
            "reference_exposures": assembly.reference.exposures,
            "treated_exposures": assembly.treated.exposures,
        },
        (),
    )


def _functional_estimate(criterion, objective, assembly, evidence):
    if (
        not isinstance(evidence, AssemblyFunctionAssessment)
        or evidence.observed is None
    ):
        return None, "missing_functional_evidence"
    if evidence.observed.context != objective.functional_context:
        return None, "incompatible_functional_context"
    # An observed-change requirement can use compatible observations even
    # when the optional assembly model has mismatched inputs of its own.
    match = _functional_match(assembly, evidence.observed, None)
    if match.status == "incompatible":
        return None, "incompatible_functional_exposure"
    if match.status != "compatible":
        return None, "missing_functional_readout"
    if criterion.measure == "observed_change":
        return evidence.observed_change, "missing_functional_contrast"
    if (
        evidence.model_match.status == "incompatible"
        or evidence.functional_match.status == "incompatible"
    ):
        return None, "incompatible_model_evidence"
    return evidence.residual, "missing_model_residual"


def _estimate(criterion, objective, assembly, evidence):
    if criterion.measure == "fraction":
        values = {row.assembly_id: row.estimate for row in assembly.treated.fractions}
        return values.get(criterion.assembly_id), "missing_assembly_fraction"
    if criterion.measure == "shift":
        values = {row.state.assembly_id: row.change for row in assembly.shifts}
        return values.get(criterion.assembly_id), "missing_assembly_shift"
    if criterion.measure == "total_variation":
        return assembly.total_variation, "incomplete_assembly_distribution"
    return _functional_estimate(criterion, objective, assembly, evidence)


def _decide(criterion, objective, assembly, evidence, match):
    if match.status != "compatible":
        reason = (
            "missing_assembly_evidence"
            if match.status == "missing"
            else "incompatible_assembly_evidence"
        )
        return AssemblyCriterionDecision(criterion, "unresolved", reason)
    estimate, absent_reason = _estimate(criterion, objective, assembly, evidence)
    if estimate is None:
        return AssemblyCriterionDecision(criterion, "unresolved", absent_reason)
    if estimate.unit != criterion.unit:
        raise ValueError("criterion and estimate units must agree")
    status, reason = _threshold_decision(criterion, estimate)
    return AssemblyCriterionDecision(criterion, status, reason, estimate)


def select_assembly_candidates(
    objective: AssemblyDesignObjective,
    *,
    candidates: Iterable[AssemblyDesignCandidate],
) -> AssemblyCandidateSelection:
    """Evaluate measured candidate exposures against every declared requirement.

    Match the original sample context, states, normalization and exact ordered
    reference and treated histories. Compare each enclosing interval directly
    with its inclusive criterion. Candidate IDs may recur at distinct
    exposures. Preserve original reports, context and uncertainty diagnoses.
    Any definite failure rejects the exposure. An omitted, incompatible or
    overlapping requirement leaves an exposure unresolved in the absence of
    a definite failure.
    """
    if not isinstance(objective, AssemblyDesignObjective):
        raise TypeError("selection requires an AssemblyDesignObjective")
    decisions = []
    keys = set()
    for candidate in candidates:
        if not isinstance(candidate, AssemblyDesignCandidate):
            raise TypeError("selection requires AssemblyDesignCandidate records")
        key = candidate.candidate_id, candidate.treated_exposures
        if key in keys:
            raise ValueError("each candidate and treated history must be distinct")
        keys.add(key)
        evidence = candidate.evidence
        assembly = (
            evidence.assembly
            if isinstance(evidence, AssemblyFunctionAssessment)
            else evidence
        )
        match = _evidence_match(objective, candidate, assembly)
        criteria = tuple(
            _decide(item, objective, assembly, evidence, match)
            for item in objective.criteria
        )
        decisions.append(
            AssemblyCandidateDecision(
                candidate,
                _selection_status(row.status for row in criteria),
                match,
                criteria,
            )
        )
    return AssemblyCandidateSelection(objective, tuple(decisions))
