"""Combine functional and conformational design goals at one declared exposure."""

from collections.abc import Mapping
from dataclasses import dataclass

from .conformational_design import (
    ConformationalDesignEvidence,
    EvidenceMatch,
    KineticDesignEvidence,
    _match,
)
from .conformational_selection import (
    ConformationalCandidateDecision,
    ConformationalDesignObjective,
    select_conformational_candidates,
)
from .functional_design import (
    _ASSAY_FIELDS,
    FunctionalCandidateDecision,
    FunctionalDesignObjective,
    _selection_status,
    _Status,
    select_functional_candidates,
)
from .functional_dose_profile import FunctionalDoseProfile, _dose_label
from .functional_modulation import _text
from .pose_evaluation import SitePoseEvaluations


@dataclass(frozen=True)
class AllostericDesignObjective:
    """Functional and conformational goals for a shared target and dose pair."""

    functional: FunctionalDesignObjective
    conformational: ConformationalDesignObjective

    def __post_init__(self):
        if not isinstance(self.functional, FunctionalDesignObjective):
            raise TypeError("a functional design objective is required")
        if not isinstance(self.conformational, ConformationalDesignObjective):
            raise TypeError("a conformational design objective is required")
        if any(
            (row.probe_concentration, row.intervention_concentration) != self.dose_pair
            for row in self.functional.criteria
        ):
            raise ValueError("declare one shared dose pair per joint objective")
        context = self.conformational.context
        if context.target != self.functional.target:
            raise ValueError(
                "both objectives must identify the same receptor construct"
            )
        if context.conditions != self.functional.conditions:
            raise ValueError(
                "both objectives must declare the same biological conditions"
            )
        if context.probe != self.probe_label:
            raise ValueError(
                f"the conformational objective must use probe {self.probe_label!r}"
            )

    @property
    def dose_pair(self) -> tuple[float, float]:
        """Return the probe and modulator doses in the functional objective unit."""
        criterion = self.functional.criteria[0]
        return criterion.probe_concentration, criterion.intervention_concentration

    @property
    def probe_label(self) -> str:
        """Return the fixed-dose probe identity used by conformational evidence."""
        return _dose_label(
            self.functional.probe, self.dose_pair[0], self.functional.concentration_unit
        )

    def modulator_label(self, compound: str) -> str:
        """Return the fixed-dose intervention identity for the supplied compound."""
        return _dose_label(
            compound, self.dose_pair[1], self.functional.concentration_unit
        )


@dataclass(frozen=True)
class AllostericCandidateEvidence:
    """Optional input reports for one compound, with any declared structural site."""

    functional: FunctionalDoseProfile | None = None
    conformational: ConformationalDesignEvidence | KineticDesignEvidence | None = None
    site_id: str | None = None
    site_poses: SitePoseEvaluations | None = None

    def __post_init__(self):
        if self.functional is not None and not isinstance(
            self.functional, FunctionalDoseProfile
        ):
            raise TypeError("functional evidence must be a dose profile")
        if self.conformational is not None and not isinstance(
            self.conformational, (ConformationalDesignEvidence, KineticDesignEvidence)
        ):
            raise TypeError("conformational evidence must be a design report")
        if self.site_id is not None:
            _text(self.site_id, "site ID")
        if self.site_poses is not None and not isinstance(
            self.site_poses, SitePoseEvaluations
        ):
            raise TypeError("site pose evidence must be a SitePoseEvaluations report")


@dataclass(frozen=True)
class AllostericCandidateDecision:
    """One compound's eligibility with its original reports and match diagnostics."""

    candidate_id: str
    status: _Status
    evidence: AllostericCandidateEvidence
    functional_match: EvidenceMatch
    conformational_match: EvidenceMatch
    site_pose_match: EvidenceMatch
    functional: FunctionalCandidateDecision | None
    conformational: ConformationalCandidateDecision | None


@dataclass(frozen=True)
class AllostericCandidateSelection:
    """Traceable compound decisions for the objective's declared exposure."""

    objective: AllostericDesignObjective
    decisions: tuple[AllostericCandidateDecision, ...]

    @property
    def selected(self) -> tuple[str, ...]:
        """Return compounds meeting both the functional and conformational goals."""
        return tuple(
            row.candidate_id for row in self.decisions if row.status == "meets"
        )


def _functional_assay_match(
    compound, profile, expected, concentration_unit, missing=()
):
    assay = profile.assay
    context = {field: getattr(expected, field) for field in _ASSAY_FIELDS}
    observed = {field: getattr(assay, field) for field in _ASSAY_FIELDS}
    return _match(
        dict(context, intervention=compound, concentration_unit=concentration_unit),
        dict(
            observed,
            intervention=assay.intervention,
            concentration_unit=profile.concentration_unit,
        ),
        missing,
    )


def _functional_decision(compound, profile, objective):
    if profile is None:
        return EvidenceMatch("missing"), None
    expected = objective.functional
    same_unit = profile.concentration_unit == expected.concentration_unit
    has_dose = any(
        (point.probe_concentration, point.intervention_concentration)
        == objective.dose_pair
        for point in profile.comparisons
    )
    match = _functional_assay_match(
        compound,
        profile,
        expected,
        expected.concentration_unit,
        ("dose_pair",) if same_unit and not has_dose else (),
    )
    if match.status == "incompatible":
        return match, None
    selection = select_functional_candidates({compound: profile}, objective=expected)
    return match, selection.decisions[0]


def _conformational_decision(compound, evidence, objective):
    if evidence is None:
        return EvidenceMatch("missing"), None
    design = (
        evidence.design if isinstance(evidence, KineticDesignEvidence) else evidence
    )
    population = design.population
    expected = objective.conformational.context
    fields = (
        "target",
        "conditions",
        "probe",
        "state",
        "state_definition",
        "temperature",
    )
    context = {field: getattr(expected, field) for field in fields}
    observed = {field: getattr(population.context, field) for field in fields}
    label = objective.modulator_label(compound)
    match = _match(
        dict(context, modulator_exposure=label),
        dict(observed, modulator_exposure=population.modulator),
        (),
    )
    if match.status != "compatible":
        return match, None
    selection = select_conformational_candidates(
        objective.conformational, candidates={label: evidence}
    )
    return match, selection.decisions[0]


def _site_pose_match(compound, evidence, functional_match):
    poses = evidence.site_poses
    if poses is None:
        return EvidenceMatch("missing")
    site = evidence.site_id
    assay_site = (
        evidence.functional.assay.site_id
        if functional_match.status == "compatible"
        else None
    )
    expected = site if site is not None else assay_site
    observed = poses.pharmacophores.features.site.site_id
    wrong_site = expected is not None and (
        observed != expected or (assay_site is not None and assay_site != expected)
    )
    wrong_compound = any(candidate != compound for candidate, _ in poses.pose_keys)
    mismatches = tuple(
        name
        for name, wrong in (("site_id", wrong_site), ("candidate_id", wrong_compound))
        if wrong
    )
    missing = tuple(
        name
        for name, absent in (
            ("site_id", expected is None),
            ("pose", not poses.pose_keys),
        )
        if absent
    )
    if mismatches:
        return EvidenceMatch("incompatible", mismatches, missing)
    return EvidenceMatch("incomplete" if missing else "compatible", missing=missing)


def select_allosteric_candidates(
    candidates: Mapping[str, AllostericCandidateEvidence],
    *,
    objective: AllostericDesignObjective,
) -> AllostericCandidateSelection:
    """Select compounds meeting functional and conformational goals at one exposure.

    Candidate keys identify the undosed compound. The functional objective fixes
    the dose pair in its declared concentration unit. Use the same target and
    relevant biological conditions across modalities. Conformational reports
    name the exact exposure using the objective's probe and modulator labels.
    Match the supplied functional profile and conformational report independently
    before evaluating their own criteria. A definite failure at this exposure
    fails the candidate. Missing or incompatible evidence leaves its branch
    unresolved. Selection requires both branches to meet all requirements.

    Preserve optional affinity and site/pose evidence with its existing reports.
    A pose report is attributed by candidate and declared site ID. This checks
    correspondence of caller-supplied identifiers. Both optional modalities
    are supporting evidence and do not change eligibility. Use jointly enclosing
    intervals for any simultaneous uncertainty claim.
    """
    if not isinstance(objective, AllostericDesignObjective):
        raise TypeError("an allosteric design objective is required")
    decisions = []
    for compound, evidence in candidates.items():
        _text(compound, "candidate ID")
        if not isinstance(evidence, AllostericCandidateEvidence):
            raise TypeError("candidates require AllostericCandidateEvidence")
        functional_match, functional = _functional_decision(
            compound, evidence.functional, objective
        )
        conformational_match, conformational = _conformational_decision(
            compound, evidence.conformational, objective
        )
        status = _selection_status(
            "unresolved" if result is None else result.status
            for result in (functional, conformational)
        )
        decisions.append(
            AllostericCandidateDecision(
                compound,
                status,
                evidence,
                functional_match,
                conformational_match,
                _site_pose_match(compound, evidence, functional_match),
                functional,
                conformational,
            )
        )
    return AllostericCandidateSelection(objective, tuple(decisions))
