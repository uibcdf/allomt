"""Validate tested-dose selectivity decisions across receptor contexts."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass

from .conformational_design import EvidenceMatch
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
from .dose_selectivity import (
    AllostericDoseDecision,
    AllostericDoseObjective,
    AllostericDoseSelection,
    _positive_dose,
)
from .functional_design import _Status


@dataclass(frozen=True)
class DoseSelectivityReference:
    """One compound and tested dose against a frozen receptor objective."""

    case_id: str
    group: str
    candidate_id: str
    objective: AllostericDoseObjective
    concentration: float
    expected: _Status
    source: str
    rationale: str

    def __post_init__(self):
        _reference_fields(self)
        if not isinstance(self.objective, AllostericDoseObjective):
            raise TypeError("a dose panel case requires an AllostericDoseObjective")
        dose = _positive_dose(self.concentration)
        if dose not in self.objective.concentrations:
            raise ValueError(
                "the reference concentration must be on the frozen dose grid"
            )
        object.__setattr__(self, "concentration", dose)


@dataclass(frozen=True)
class DoseSelectivityPanelCase:
    """Paired decisions and receptor evidence at the reference exposure."""

    reference: DoseSelectivityReference
    selectivity: _Outcome
    target_only: _Outcome
    decision: AllostericDoseDecision | None = None
    matches: dict[str, EvidenceMatch] | None = None
    failure: DesignDecisionExecutionFailure | None = None


@dataclass(frozen=True)
class DoseSelectivityPairedSummary:
    """Agreement and availability on cases with resolved dose references."""

    both_correct: int
    only_selectivity_correct: int
    only_target_correct: int
    both_incorrect: int
    only_selectivity_called: int
    only_target_called: int
    neither_called: int

    @property
    def both_called(self) -> int:
        """Count cases with two definite decisions available for comparison."""
        return (
            self.both_correct
            + self.only_selectivity_correct
            + self.only_target_correct
            + self.both_incorrect
        )


@dataclass(frozen=True)
class DoseSelectivityPanelSummary:
    """Outcome and coverage metrics for a group of declared exposures."""

    selectivity: DesignDecisionMethodSummary
    target_only: DesignDecisionMethodSummary
    paired: DoseSelectivityPairedSummary


@dataclass(frozen=True)
class DoseSelectivityPanel:
    """Per-dose scientific decisions and descriptive benchmark metrics."""

    cases: tuple[DoseSelectivityPanelCase, ...]
    overall: DoseSelectivityPanelSummary
    groups: dict[str, DoseSelectivityPanelSummary]


def _evaluate_case(reference, report):
    if report is None:
        return DoseSelectivityPanelCase(reference, "not_run", "not_run")
    if isinstance(report, DesignDecisionExecutionFailure):
        return DoseSelectivityPanelCase(
            reference, "execution_failed", "execution_failed", failure=report
        )
    if not isinstance(report, AllostericDoseSelection):
        raise TypeError(
            "supply a dose selection or an execution failure per evaluated case"
        )
    if report.objective != reference.objective:
        raise ValueError(
            f"case {reference.case_id!r} must use the frozen dose objective"
        )
    candidates = tuple(
        row for row in report.candidates if row.candidate_id == reference.candidate_id
    )
    if len(candidates) != 1:
        raise ValueError(
            f"case {reference.case_id!r} must report its declared candidate once"
        )
    candidate = candidates[0]
    doses = tuple(
        row for row in candidate.doses if row.concentration == reference.concentration
    )
    if len(doses) != 1:
        raise ValueError(
            f"case {reference.case_id!r} must report its declared concentration once"
        )
    decision = doses[0]
    target = reference.objective.target_context
    primary = (
        decision.joint_target
        if reference.concentration in reference.objective.target_states
        else decision.contexts[target]
    )
    target_only = "unresolved" if primary is None else primary.status
    return DoseSelectivityPanelCase(
        reference,
        decision.status,
        target_only,
        decision=decision,
        matches=dict(candidate.matches),
    )


def _summarize(cases):
    correctness, availability = _paired_counts(cases, "selectivity", "target_only")
    return DoseSelectivityPanelSummary(
        _method_summary(cases, "selectivity"),
        _method_summary(cases, "target_only"),
        DoseSelectivityPairedSummary(
            both_correct=correctness[True, True],
            only_selectivity_correct=correctness[True, False],
            only_target_correct=correctness[False, True],
            both_incorrect=correctness[False, False],
            only_selectivity_called=availability[True, False],
            only_target_called=availability[False, True],
            neither_called=availability[False, False],
        ),
    )


def evaluate_dose_selectivity_panel(
    references: Iterable[DoseSelectivityReference],
    *,
    reports: Mapping[
        str, AllostericDoseSelection | DesignDecisionExecutionFailure | None
    ],
) -> DoseSelectivityPanel:
    """Compare full selectivity and target-only calls at the same tested doses.

    Each report must match the reference objective, compound and concentration.
    Target-only uses the native primary target decision, including conformational
    requirements when declared for that exposure. The full selector also
    requires the declared comparator results and cross-context contrasts.

    Unresolved references remain in the matrices and outside agreement
    denominators. Preserve scientific abstention, cases without a report,
    failed executions and assay compatibility. Summaries use the declared
    study or control groups alongside the whole panel.
    """
    cases = tuple(
        _evaluate_case(reference, report)
        for reference, report in _pair_references(
            references, reports, DoseSelectivityReference
        )
    )
    return DoseSelectivityPanel(
        cases,
        _summarize(cases),
        {group: _summarize(rows) for group, rows in _case_groups(cases).items()},
    )
