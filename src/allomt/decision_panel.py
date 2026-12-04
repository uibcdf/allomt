"""Evaluate joint and functional-only design decisions against frozen cases."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from typing import Literal

from .allosteric_selection import (
    AllostericCandidateDecision,
    AllostericCandidateSelection,
    AllostericDesignObjective,
)
from .functional_design import _Status
from .functional_modulation import _text

_Outcome = Literal["meets", "fails", "unresolved", "not_run", "execution_failed"]
_REFERENCE_OUTCOMES = ("meets", "fails", "unresolved")
_CALLED = ("meets", "fails")
_OUTCOMES = (*_REFERENCE_OUTCOMES, "not_run", "execution_failed")


def _reference_fields(reference):
    for field in ("case_id", "group", "candidate_id", "source", "rationale"):
        _text(getattr(reference, field), field)
    if reference.expected not in _REFERENCE_OUTCOMES:
        raise ValueError("reference outcome must be meets, fails or unresolved")


@dataclass(frozen=True)
class DesignDecisionReference:
    """One candidate and declared exposure with a reference outcome and provenance."""

    case_id: str
    group: str
    candidate_id: str
    objective: AllostericDesignObjective
    expected: _Status
    source: str
    rationale: str

    def __post_init__(self):
        _reference_fields(self)
        if not isinstance(self.objective, AllostericDesignObjective):
            raise TypeError("a panel case requires an AllostericDesignObjective")


@dataclass(frozen=True)
class DesignDecisionExecutionFailure:
    """The diagnostic of an attempted case without a usable selection report."""

    reason: str

    def __post_init__(self):
        _text(self.reason, "execution failure reason")


@dataclass(frozen=True)
class DesignDecisionPanelCase:
    """Reference, predictions and available native evidence for one case."""

    reference: DesignDecisionReference
    joint: _Outcome
    functional_only: _Outcome
    decision: AllostericCandidateDecision | None = None
    failure: DesignDecisionExecutionFailure | None = None


@dataclass(frozen=True)
class DesignDecisionOutcomeCounts:
    """Reported outcomes for cases having one reference label."""

    reference: _Status
    meets: int
    fails: int
    unresolved: int
    not_run: int
    execution_failed: int

    @property
    def cases(self) -> int:
        """Count all cases with this reference label."""
        return (
            self.meets
            + self.fails
            + self.unresolved
            + self.not_run
            + self.execution_failed
        )

    @property
    def called(self) -> int:
        """Count decisions that establish eligibility or ineligibility."""
        return self.meets + self.fails


@dataclass(frozen=True)
class DesignDecisionMethodSummary:
    """Decision counts and denominators for one selection method."""

    outcomes: tuple[DesignDecisionOutcomeCounts, ...]

    @property
    def resolved_references(self) -> int:
        """Count eligible and ineligible reference exposures."""
        return sum(row.cases for row in self.outcomes if row.reference in _CALLED)

    @property
    def calls_on_resolved_references(self) -> int:
        """Count decisions whose reference is resolved."""
        return sum(row.called for row in self.outcomes if row.reference in _CALLED)

    @property
    def correct_calls(self) -> int:
        """Count selections and rejections matching a resolved reference."""
        return sum(
            getattr(row, row.reference)
            for row in self.outcomes
            if row.reference in _CALLED
        )

    @property
    def false_selections(self) -> int:
        """Count selections with a reference that fails the declared objective."""
        return sum(row.meets for row in self.outcomes if row.reference == "fails")

    @property
    def false_rejections(self) -> int:
        """Count rejections with a reference that meets the declared objective."""
        return sum(row.fails for row in self.outcomes if row.reference == "meets")

    @property
    def resolved_reference_coverage(self) -> float | None:
        """Fraction of resolved reference cases receiving a definite call."""
        count = self.resolved_references
        return self.calls_on_resolved_references / count if count else None

    @property
    def agreement_among_calls(self) -> float | None:
        """Fraction of definite calls that agree with a resolved reference."""
        count = self.calls_on_resolved_references
        return self.correct_calls / count if count else None


@dataclass(frozen=True)
class DesignDecisionPairedSummary:
    """Agreement and availability paired on cases with resolved references."""

    both_correct: int
    only_joint_correct: int
    only_functional_correct: int
    both_incorrect: int
    only_joint_called: int
    only_functional_called: int
    neither_called: int

    @property
    def both_called(self) -> int:
        """Count cases supporting a comparison of two definite decisions."""
        return (
            self.both_correct
            + self.only_joint_correct
            + self.only_functional_correct
            + self.both_incorrect
        )


@dataclass(frozen=True)
class DesignDecisionPanelSummary:
    """Method and paired metrics for a declared case set."""

    joint: DesignDecisionMethodSummary
    functional_only: DesignDecisionMethodSummary
    paired: DesignDecisionPairedSummary


@dataclass(frozen=True)
class DesignDecisionPanel:
    """Per-case results and descriptive metrics for the panel and its groups."""

    cases: tuple[DesignDecisionPanelCase, ...]
    overall: DesignDecisionPanelSummary
    groups: dict[str, DesignDecisionPanelSummary]


def _evaluate_case(reference, report):
    if report is None:
        return DesignDecisionPanelCase(reference, "not_run", "not_run")
    if isinstance(report, DesignDecisionExecutionFailure):
        return DesignDecisionPanelCase(
            reference, "execution_failed", "execution_failed", failure=report
        )
    if not isinstance(report, AllostericCandidateSelection):
        raise TypeError(
            "supply a joint selection or an execution failure per evaluated case"
        )
    if report.objective != reference.objective:
        raise ValueError(
            f"case {reference.case_id!r} must use the frozen design objective"
        )
    found = tuple(
        row for row in report.decisions if row.candidate_id == reference.candidate_id
    )
    if len(found) != 1:
        raise ValueError(
            f"case {reference.case_id!r} must report its declared candidate once"
        )
    decision = found[0]
    function = decision.functional
    functional_only = "unresolved" if function is None else function.status
    return DesignDecisionPanelCase(
        reference, decision.status, functional_only, decision=decision
    )


def _method_summary(cases, method):
    counts = {
        reference: dict.fromkeys(_OUTCOMES, 0) for reference in _REFERENCE_OUTCOMES
    }
    for case in cases:
        counts[case.reference.expected][getattr(case, method)] += 1
    return DesignDecisionMethodSummary(
        tuple(
            DesignDecisionOutcomeCounts(reference, **values)
            for reference, values in counts.items()
        )
    )


def _paired_counts(cases, primary, baseline):
    correctness = dict.fromkeys(
        ((True, True), (True, False), (False, True), (False, False)), 0
    )
    availability = dict.fromkeys(((True, False), (False, True), (False, False)), 0)
    for case in cases:
        expected = case.reference.expected
        if expected not in _CALLED:
            continue
        first, second = getattr(case, primary), getattr(case, baseline)
        called = first in _CALLED, second in _CALLED
        if all(called):
            correctness[first == expected, second == expected] += 1
        else:
            availability[called] += 1
    return correctness, availability


def _paired_summary(cases):
    correctness, availability = _paired_counts(cases, "joint", "functional_only")
    return DesignDecisionPairedSummary(
        both_correct=correctness[True, True],
        only_joint_correct=correctness[True, False],
        only_functional_correct=correctness[False, True],
        both_incorrect=correctness[False, False],
        only_joint_called=availability[True, False],
        only_functional_called=availability[False, True],
        neither_called=availability[False, False],
    )


def _summarize(cases):
    return DesignDecisionPanelSummary(
        _method_summary(cases, "joint"),
        _method_summary(cases, "functional_only"),
        _paired_summary(cases),
    )


def _pair_references(references, reports, reference_type):
    keyed = {}
    for reference in references:
        if not isinstance(reference, reference_type):
            raise TypeError(f"supply {reference_type.__name__} cases")
        if reference.case_id in keyed:
            raise ValueError("reference case IDs must be unique")
        keyed[reference.case_id] = reference
    if not keyed:
        raise ValueError("declare at least one reference case")
    if reports.keys() - keyed.keys():
        raise ValueError("case reports must use declared reference case IDs")
    return ((reference, reports.get(case_id)) for case_id, reference in keyed.items())


def _case_groups(cases):
    grouped = {}
    for case in cases:
        grouped.setdefault(case.reference.group, []).append(case)
    return grouped


def evaluate_design_decision_panel(
    references: Iterable[DesignDecisionReference],
    *,
    reports: Mapping[
        str, AllostericCandidateSelection | DesignDecisionExecutionFailure | None
    ],
) -> DesignDecisionPanel:
    """Compare joint and functional-only calls on the same frozen exposures.

    Every evaluated case must agree with the declared objective and candidate.
    The baseline uses the very same checked functional decision for each case.
    An omitted case counts as not run. An attempted failure retains its
    diagnostic. Unresolved reference cases are visible in the outcome counts
    and excluded from correctness denominators. Group labels preserve related
    studies or control cohorts in the descriptive summaries.
    """
    cases = tuple(
        _evaluate_case(reference, report)
        for reference, report in _pair_references(
            references, reports, DesignDecisionReference
        )
    )
    return DesignDecisionPanel(
        cases,
        _summarize(cases),
        {group: _summarize(rows) for group, rows in _case_groups(cases).items()},
    )
