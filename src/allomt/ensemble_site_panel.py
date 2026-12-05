"""Benchmark state-dependent pocket criteria on paired structural cases."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass

from .decision_panel import (
    DesignDecisionExecutionFailure,
    DesignDecisionMethodSummary,
    _case_groups,
    _method_summary,
    _Outcome,
    _pair_references,
    _paired_counts,
    _reference_fields,
)
from .ensemble_routes import EnsembleRouteComparison
from .ensemble_site_selection import (
    EnsembleSiteCandidate,
    EnsembleSiteDecision,
    EnsembleSiteObjective,
    select_ensemble_sites,
)
from .functional_design import _selection_status, _Status


@dataclass(frozen=True)
class EnsembleSitePanelReference:
    """An expected decision under a frozen site objective and its provenance."""

    case_id: str
    group: str
    candidate_id: str
    objective: EnsembleSiteObjective
    expected: _Status
    source: str
    rationale: str

    def __post_init__(self):
        _reference_fields(self)
        if not isinstance(self.objective, EnsembleSiteObjective):
            raise TypeError("a pocket panel case requires an EnsembleSiteObjective")
        if {row.measure for row in self.objective.criteria} != {
            "availability",
            "simultaneous",
        }:
            raise ValueError(
                "panel objectives require availability and simultaneous criteria"
            )


@dataclass(frozen=True)
class EnsembleSitePanelObservation:
    """The common frame and candidate evidence for both decisions."""

    comparison: EnsembleRouteComparison
    candidate: EnsembleSiteCandidate


@dataclass(frozen=True)
class EnsembleSitePanelCase:
    """The reference, paired outcomes and original site decision or diagnostic."""

    reference: EnsembleSitePanelReference
    joint: _Outcome
    accessibility_only: _Outcome
    decision: EnsembleSiteDecision | None = None
    failure: DesignDecisionExecutionFailure | None = None


@dataclass(frozen=True)
class EnsembleSitePanelPairedSummary:
    """Agreement and missing calls paired on resolved reference cases."""

    both_correct: int
    only_joint_correct: int
    only_accessibility_correct: int
    both_incorrect: int
    only_joint_called: int
    only_accessibility_called: int
    neither_called: int

    @property
    def both_called(self) -> int:
        """Count resolved cases receiving a definite call from both methods."""
        return (
            self.both_correct
            + self.only_joint_correct
            + self.only_accessibility_correct
            + self.both_incorrect
        )


@dataclass(frozen=True)
class EnsembleSitePanelSummary:
    """Method summaries and matched comparisons for a declared cohort."""

    joint: DesignDecisionMethodSummary
    accessibility_only: DesignDecisionMethodSummary
    paired: EnsembleSitePanelPairedSummary


@dataclass(frozen=True)
class EnsembleSitePanel:
    """Individual decisions and descriptive metrics by declared cohort."""

    cases: tuple[EnsembleSitePanelCase, ...]
    overall: EnsembleSitePanelSummary
    groups: dict[str, EnsembleSitePanelSummary]

    @property
    def accessible_summary(self) -> EnsembleSitePanelSummary:
        """Summarize paired outcomes among cases that meet the accessibility baseline.

        Resolved references in this cohort define coverage and correctness.
        Cases with unresolved references remain visible in the outcome counts.
        """
        return _summarize(
            tuple(row for row in self.cases if row.accessibility_only == "meets")
        )


def _evaluate_case(reference, observation):
    if observation is None:
        return EnsembleSitePanelCase(reference, "not_run", "not_run")
    if isinstance(observation, DesignDecisionExecutionFailure):
        return EnsembleSitePanelCase(
            reference, "execution_failed", "execution_failed", failure=observation
        )
    if not isinstance(observation, EnsembleSitePanelObservation):
        raise TypeError("supply a pocket observation or an execution failure")
    if observation.candidate.site_id != reference.candidate_id:
        raise ValueError(f"case {reference.case_id!r} must use its declared site")
    selection = select_ensemble_sites(
        observation.comparison, (observation.candidate,), objective=reference.objective
    )
    decision = selection.decisions[reference.candidate_id]
    baseline = _selection_status(
        row.status
        for row in decision.criteria
        if row.criterion.measure == "availability"
    )
    return EnsembleSitePanelCase(reference, decision.status, baseline, decision)


def _summarize(cases):
    correctness, availability = _paired_counts(cases, "joint", "accessibility_only")
    return EnsembleSitePanelSummary(
        _method_summary(cases, "joint"),
        _method_summary(cases, "accessibility_only"),
        EnsembleSitePanelPairedSummary(
            both_correct=correctness[True, True],
            only_joint_correct=correctness[True, False],
            only_accessibility_correct=correctness[False, True],
            both_incorrect=correctness[False, False],
            only_joint_called=availability[True, False],
            only_accessibility_called=availability[False, True],
            neither_called=availability[False, False],
        ),
    )


def evaluate_ensemble_site_panel(
    references: Iterable[EnsembleSitePanelReference],
    *,
    observations: Mapping[
        str, EnsembleSitePanelObservation | DesignDecisionExecutionFailure | None
    ],
) -> EnsembleSitePanel:
    """Compare a frozen joint objective with its identical availability criteria.

    Both methods consume one site decision on the same candidate and weighted
    frames. The baseline uses its recorded availability criteria alone.
    Preserve missing runs, attempted failures and abstentions as distinct
    outcomes. Correctness denominators include resolved references only.
    """
    cases = tuple(
        _evaluate_case(reference, observation)
        for reference, observation in _pair_references(
            references, observations, EnsembleSitePanelReference
        )
    )
    return EnsembleSitePanel(
        cases,
        _summarize(cases),
        {group: _summarize(rows) for group, rows in _case_groups(cases).items()},
    )
