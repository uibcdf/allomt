"""Compare complete route decisions with their shared relay on the same frames."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, replace
from itertools import pairwise

from .decision_panel import (
    DesignDecisionExecutionFailure,
    DesignDecisionMethodSummary,
    _case_groups,
    _method_summary,
    _Outcome,
    _pair_references,
    _paired_counts,
)
from .ensemble_routes import _edge
from .ensemble_site_panel import (
    EnsembleSitePanelCase,
    EnsembleSitePanelObservation,
    EnsembleSitePanelReference,
    _evaluate_case,
)
from .ensemble_site_selection import EnsembleSiteDecision, select_ensemble_sites
from .functional_modulation import _text


@dataclass(frozen=True)
class EnsembleSiteRelayCase:
    """One candidate decision and the decision using its shared relay alone."""

    selection: EnsembleSitePanelCase
    relay_decision: EnsembleSiteDecision | None = None

    @property
    def reference(self) -> EnsembleSitePanelReference:
        """The reference common to all three calls."""
        return self.selection.reference

    @property
    def joint(self) -> _Outcome:
        """The outcome requiring accessibility and a complete route."""
        return self.selection.joint

    @property
    def relay_only(self) -> _Outcome:
        """The outcome requiring accessibility and the shared relay."""
        if self.relay_decision is None:
            return self.joint
        return self.relay_decision.status

    @property
    def accessibility_only(self) -> _Outcome:
        """The outcome requiring only accessibility."""
        return self.selection.accessibility_only


@dataclass(frozen=True)
class EnsembleSiteRelayPairedSummary:
    """Agreement and availability for complete-route and relay calls."""

    both_correct: int
    only_joint_correct: int
    only_relay_correct: int
    both_incorrect: int
    only_joint_called: int
    only_relay_called: int
    neither_called: int


@dataclass(frozen=True)
class EnsembleSiteRelayPanelSummary:
    """Descriptive metrics for all three methods on a declared cohort."""

    joint: DesignDecisionMethodSummary
    relay_only: DesignDecisionMethodSummary
    accessibility_only: DesignDecisionMethodSummary
    joint_vs_relay: EnsembleSiteRelayPairedSummary


@dataclass(frozen=True)
class EnsembleSiteRelayPanel:
    """Individual outcomes and summaries for the panel and declared groups."""

    cases: tuple[EnsembleSiteRelayCase, ...]
    overall: EnsembleSiteRelayPanelSummary
    groups: dict[str, EnsembleSiteRelayPanelSummary]

    @property
    def accessible_summary(self) -> EnsembleSiteRelayPanelSummary:
        """Summarize the same comparisons for cases meeting the accessibility baseline."""
        return _summarize(
            tuple(row for row in self.cases if row.accessibility_only == "meets")
        )


def _relay_case(reference, observation, relay_family):
    full = _evaluate_case(reference, observation)
    if full.decision is None:
        return EnsembleSiteRelayCase(full)

    comparison, candidate = observation.comparison, observation.candidate
    if relay_family not in comparison.route_families:
        raise ValueError(f"case {reference.case_id!r} needs the declared relay family")
    relay_labels = comparison.route_families[relay_family].definition.route_labels
    if len(relay_labels) != 1 or len(comparison.routes[relay_labels[0]]) != 2:
        raise ValueError("the relay family must contain exactly one direct edge")
    relay = _edge(*comparison.routes[relay_labels[0]])
    full_routes = comparison.route_families[
        candidate.route_family
    ].definition.route_labels
    for label in full_routes:
        if relay not in {_edge(*edge) for edge in pairwise(comparison.routes[label])}:
            raise ValueError("the relay edge must occur in every complete route")

    result = select_ensemble_sites(
        comparison,
        (replace(candidate, route_family=relay_family),),
        objective=reference.objective,
    )
    return EnsembleSiteRelayCase(full, result.decisions[reference.candidate_id])


def _summarize(cases):
    correctness, availability = _paired_counts(cases, "joint", "relay_only")
    return EnsembleSiteRelayPanelSummary(
        _method_summary(cases, "joint"),
        _method_summary(cases, "relay_only"),
        _method_summary(cases, "accessibility_only"),
        EnsembleSiteRelayPairedSummary(
            both_correct=correctness[True, True],
            only_joint_correct=correctness[True, False],
            only_relay_correct=correctness[False, True],
            both_incorrect=correctness[False, False],
            only_joint_called=availability[True, False],
            only_relay_called=availability[False, True],
            neither_called=availability[False, False],
        ),
    )


def evaluate_ensemble_site_relay_panel(
    references: Iterable[EnsembleSitePanelReference],
    *,
    observations: Mapping[
        str, EnsembleSitePanelObservation | DesignDecisionExecutionFailure | None
    ],
    relay_family: str,
) -> EnsembleSiteRelayPanel:
    """Compare a complete route with a specified common edge and accessibility.

    Each observation uses one comparison containing both the candidate's
    complete routes and a named singleton family giving the shared edge.
    Evaluate the same criteria, receptor, frame weights and pocket observations
    for both route families. Preserve differences in observation coverage and
    keep unresolved references outside the correctness denominators.
    """
    _text(relay_family, "relay family")
    cases = tuple(
        _relay_case(ref, observation, relay_family)
        for ref, observation in _pair_references(
            references, observations, EnsembleSitePanelReference
        )
    )
    return EnsembleSiteRelayPanel(
        cases,
        _summarize(cases),
        {group: _summarize(rows) for group, rows in _case_groups(cases).items()},
    )
