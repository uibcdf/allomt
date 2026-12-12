"""Select state-dependent pockets using frame-matched allosteric evidence."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, replace
from math import ulp
from typing import Literal

from .ensemble_routes import (
    EnsembleRouteComparison,
    _compare_support,
    _support_difference,
)
from .ensemble_site_availability import (
    EnsembleSiteRouteComparison,
    SiteFrameAvailability,
    compare_ensemble_site_availability,
)
from .functional_design import _criterion_range, _selection_status, _threshold_decision
from .functional_modulation import FunctionalChange, _finite, _text
from .site_assessment import ReceptorContext, _atoms

_Status = Literal["meets", "fails", "unresolved"]


@dataclass(frozen=True)
class EnsemblePocketFootprint:
    """The native pocket identity and selected atoms on one original receptor frame."""

    ensemble: str
    receptor: ReceptorContext
    pocket_id: str
    atom_indices: tuple[int, ...]

    def __post_init__(self):
        _text(self.ensemble, "footprint ensemble")
        _text(self.pocket_id, "pocket_id")
        object.__setattr__(
            self,
            "atom_indices",
            _atoms(self.atom_indices, "pocket atoms", len(self.receptor.atom_groups)),
        )


@dataclass(frozen=True)
class EnsembleSiteCandidate:
    """A common site definition, route family and its supplied pocket observations."""

    site_id: str
    site_definition: str
    route_family: str
    availability: Mapping[str, SiteFrameAvailability]
    footprints: tuple[EnsemblePocketFootprint, ...] = ()


@dataclass(frozen=True)
class EnsembleSiteCriterion:
    """An inclusive support range, optionally relative to another condition.

    Coverage must meet its floor in each named condition. Absolute support
    ranges use [0, 1] and differences use [-1, 1].
    """

    measure: Literal["availability", "simultaneous"]
    ensemble: str
    minimum: float | None = None
    maximum: float | None = None
    minimum_coverage: float = 0.0
    comparator: str | None = None

    def __post_init__(self):
        if self.measure not in ("availability", "simultaneous"):
            raise ValueError("measure must be availability or simultaneous")
        _text(self.ensemble, "ensemble")
        lower_limit = 0.0
        if self.comparator is not None:
            _text(self.comparator, "comparator")
            if self.comparator == self.ensemble:
                raise ValueError("comparator must identify a different ensemble")
            lower_limit = -1.0
        minimum, maximum = _criterion_range(self.minimum, self.maximum)
        for value in (minimum, maximum):
            if value is not None and not lower_limit <= value <= 1.0:
                raise ValueError("threshold is outside the measure's support range")
        coverage = _finite(self.minimum_coverage, "minimum_coverage")
        if not 0.0 <= coverage <= 1.0:
            raise ValueError("minimum_coverage must be between zero and one")
        object.__setattr__(self, "minimum", minimum)
        object.__setattr__(self, "maximum", maximum)
        object.__setattr__(self, "minimum_coverage", coverage)


@dataclass(frozen=True)
class EnsembleSiteObjective:
    """The common criteria and preferred receptor cohort for downstream use."""

    preferred_ensemble: str
    criteria: tuple[EnsembleSiteCriterion, ...]

    def __post_init__(self):
        _text(self.preferred_ensemble, "preferred ensemble")
        criteria = tuple(self.criteria)
        if not criteria or len(set(criteria)) != len(criteria):
            raise ValueError("supply nonempty, distinct site criteria")
        object.__setattr__(self, "criteria", criteria)


@dataclass(frozen=True)
class EnsembleSiteCriterionDecision:
    """A decision with the observed-only estimate, full bounds and coverage."""

    criterion: EnsembleSiteCriterion
    status: _Status
    reason: str
    support_in_observed: float | None
    support_bounds: tuple[float, float] | None
    coverage: dict[str, float | None]


@dataclass(frozen=True)
class EnsembleSiteDecision:
    """The site decision and any preferred, positive-weight joint observations."""

    evidence: EnsembleSiteRouteComparison
    status: _Status
    criteria: tuple[EnsembleSiteCriterionDecision, ...]
    handoffs: tuple[EnsemblePocketFootprint, ...]


@dataclass(frozen=True)
class EnsembleSiteSelection:
    """Decisions on the same weighted receptor ensembles."""

    objective: EnsembleSiteObjective
    decisions: dict[str, EnsembleSiteDecision]

    @property
    def selected(self) -> tuple[str, ...]:
        """Sites whose evidence meets every declared criterion."""
        return tuple(
            site_id
            for site_id, decision in self.decisions.items()
            if decision.status == "meets"
        )


def _evaluate_criterion(criterion, evidence):
    def support(label):
        cohort = evidence.ensembles[label]
        if criterion.measure == "availability":
            return cohort.site_available
        return cohort.simultaneous

    current = support(criterion.ensemble)
    coverage = {criterion.ensemble: current.coverage}
    observed, bounds = current.support_in_observed, current.support_bounds
    roundoff = 0.0
    if criterion.comparator is not None:
        comparator = support(criterion.comparator)
        coverage[criterion.comparator] = comparator.coverage
        change = _compare_support(current, comparator)
        observed, bounds = change.difference_in_observed, change.difference_bounds
        if bounds is not None:
            # Near cancellation, the two input fractions set the precision.
            roundoff = 2 * ulp(
                max(current.support_bounds[1], comparator.support_bounds[1])
            )

    if observed is None or bounds is None:
        status, reason = "unresolved", "missing_support"
    elif any(
        value is None or _support_difference(value, criterion.minimum_coverage) < 0
        for value in coverage.values()
    ):
        status, reason = "unresolved", "insufficient_coverage"
    else:
        status, reason = _threshold_decision(
            criterion,
            FunctionalChange(observed, "dimensionless", bounds),
            less=lambda a, b: _support_difference(a, b, abs_tol=roundoff) < 0,
        )
    return EnsembleSiteCriterionDecision(
        criterion, status, reason, observed, bounds, coverage
    )


def _handoff_observations(candidate, evidence, comparison, preferred):
    joint_frames = set(evidence.ensembles[preferred].simultaneous_structure_indices)
    seen = set()
    handoffs = []
    for footprint in candidate.footprints:
        label = footprint.ensemble
        frame = footprint.receptor.structure_index
        if label not in evidence.ensembles:
            raise ValueError("footprints must identify declared ensembles")
        ensemble = comparison.ensembles[label]
        row = evidence.ensembles[label]
        if footprint.receptor != replace(row.receptor, structure_index=frame):
            raise ValueError(
                "footprint must use the same prepared receptor as the ensemble"
            )
        if row.observations is None or row.observations.frames.get(frame) is not True:
            raise ValueError(
                "footprint must identify an observed available pocket frame"
            )
        if (label, frame) in seen:
            raise ValueError(
                "each candidate can declare only one footprint per ensemble frame"
            )
        seen.add((label, frame))
        if (
            label == preferred
            and ensemble.frame_weights[frame] > 0.0
            and frame in joint_frames
        ):
            handoffs.append(footprint)
    return tuple(handoffs)


def select_ensemble_sites(
    comparison: EnsembleRouteComparison,
    candidates: Iterable[EnsembleSiteCandidate],
    *,
    objective: EnsembleSiteObjective,
) -> EnsembleSiteSelection:
    """Select supplied sites under one criterion set and a shared route comparison.

    Omit simultaneous criteria for an accessibility-only baseline. Missing
    observations remain bounded and may leave a decision unresolved. Handoffs
    require a selected site, a supplied pocket footprint and a positive-weight
    frame with observed pocket and route support in the preferred ensemble.
    The caller chooses which eligible original frame to send downstream.
    """
    labels = {objective.preferred_ensemble}
    for criterion in objective.criteria:
        labels.add(criterion.ensemble)
        if criterion.comparator is not None:
            labels.add(criterion.comparator)
    if labels - comparison.ensembles.keys():
        raise ValueError("objective must identify declared ensembles")

    decisions = {}
    for candidate in candidates:
        if candidate.site_id in decisions:
            raise ValueError("candidate site identities must be distinct")
        evidence = compare_ensemble_site_availability(
            comparison,
            site_id=candidate.site_id,
            site_definition=candidate.site_definition,
            route_family=candidate.route_family,
            availability=candidate.availability,
        )
        criteria = tuple(
            _evaluate_criterion(row, evidence) for row in objective.criteria
        )
        status = _selection_status(row.status for row in criteria)
        handoffs = _handoff_observations(
            candidate, evidence, comparison, objective.preferred_ensemble
        )
        decisions[candidate.site_id] = EnsembleSiteDecision(
            evidence, status, criteria, handoffs if status == "meets" else ()
        )
    return EnsembleSiteSelection(objective, decisions)
