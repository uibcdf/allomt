"""Interpret matched functional modulation in observed sequence variants."""

from collections.abc import Mapping
from dataclasses import dataclass, replace
from typing import Literal

from ._ackredit import CitedResult, record
from ._references import EPISTASIS, LACI, data_sources
from .functional_modulation import (
    FunctionalChange,
    FunctionalModulation,
    _difference,
    _direction,
    _neutral_margin,
    _text,
)
from .state_mechanism import StateSiteMechanism

_Direction = Literal[
    "increased", "decreased", "within_margin", "unresolved", "missing_conditions"
]
_Goal = Literal["increase", "decrease"]
_RescueResponse = Literal["modulation", "intervention_at_fixed_probe"]
_RescueStatus = Literal[
    "restored", "partial", "overcorrected", "no_improvement", "no_deficit", "unresolved"
]
_Requirement = Literal["met", "failed", "unresolved"]


@dataclass(frozen=True)
class ResidueIdentity:
    """A reference residue identified in a caller-declared numbering scheme."""

    chain_id: str
    residue_id: str
    residue_name: str

    def __post_init__(self):
        if not isinstance(self.chain_id, str):
            raise ValueError("chain ID must be a string")
        _text(self.residue_id, "residue ID")
        _text(self.residue_name, "reference residue name")


@dataclass(frozen=True)
class ResidueSubstitution:
    """One assayed substitution at an explicitly identified reference residue."""

    residue: ResidueIdentity
    replacement: str

    def __post_init__(self):
        _text(self.replacement, "replacement residue name")
        if self.replacement == self.residue.residue_name:
            raise ValueError("a substitution must change the residue identity")


def _position(residue):
    return residue.chain_id, residue.residue_id


@dataclass(frozen=True)
class FunctionalVariant:
    """One measured construct and its declared substitutions from a reference."""

    reference_construct: str
    modulation: FunctionalModulation
    substitutions: tuple[ResidueSubstitution, ...] = ()

    def __post_init__(self):
        substitutions = _variant_substitutions(
            self.reference_construct, self.modulation.assay.target, self.substitutions
        )
        object.__setattr__(self, "substitutions", substitutions)


def _variant_substitutions(reference_construct, target, substitutions):
    _text(reference_construct, "reference construct")
    substitutions = tuple(substitutions)
    if len({_position(item.residue) for item in substitutions}) != len(substitutions):
        raise ValueError("a construct may declare only one substitution per position")
    if (target == reference_construct) == bool(substitutions):
        raise ValueError(
            "construct identity and substitutions must agree with the reference"
        )
    return substitutions


@dataclass(frozen=True)
class MechanismResidue:
    """A site source or tested graph intermediate with its mapped residue ID."""

    group_index: int
    residue: ResidueIdentity
    roles: tuple[str, ...]
    source_score_loss: float | None


@dataclass(frozen=True)
class MutationMechanismHypothesis:
    """Traceable residues from a prepared receptor's state mechanism result."""

    site_id: str
    reference_construct: str
    source_id: str
    assembly: str
    structure_index: int
    chemical_state: str | int
    residues: tuple[MechanismResidue, ...]
    unmapped_groups: tuple[int, ...]


@dataclass(frozen=True)
class SubstitutionEvidence:
    """The observed substitution and its optional match to a modeled residue."""

    substitution: ResidueSubstitution
    mechanism_residue: MechanismResidue | None


@dataclass(frozen=True)
class MutationModulationComparison:
    """Functional changes attributable to a declared construct comparison."""

    reference: FunctionalVariant
    variant: FunctionalVariant
    modulation_change: FunctionalChange | None
    basal_change: FunctionalChange | None
    probe_change: FunctionalChange | None
    neutral_margin: float
    modulation_direction: _Direction
    basal_direction: _Direction
    probe_direction: _Direction
    desired_change: _Goal | None
    goal_alignment: (
        Literal[
            "toward_goal",
            "away_from_goal",
            "within_margin",
            "unresolved",
            "missing_conditions",
        ]
        | None
    )
    hypothesis: MutationMechanismHypothesis | None
    substitutions: tuple[SubstitutionEvidence, ...]


@dataclass(frozen=True)
class MutationEpistasis(CitedResult):
    """Departure from additivity on the explicitly selected response scale.

    ``additive_modulation`` retains its historical name for compatibility; its
    value follows ``response``. The comparison records still describe modulation.
    """

    first_effect: MutationModulationComparison
    second_effect: MutationModulationComparison
    double_effect: MutationModulationComparison
    additive_modulation: FunctionalChange | None
    epistasis: FunctionalChange | None
    epistasis_direction: _Direction
    add_first_to_second: FunctionalChange | None
    add_second_to_first: FunctionalChange | None
    response: str = "modulation"

    @property
    def additive_response(self) -> FunctionalChange | None:
        """The additive expectation on the explicitly selected response scale."""
        return self.additive_modulation


@dataclass(frozen=True)
class MutationRescue(CitedResult):
    """Response recovery and unmodulated function for an exact mutant cycle."""

    reference: FunctionalVariant
    affected: FunctionalVariant
    suppressor: FunctionalVariant
    double: FunctionalVariant
    response: _RescueResponse
    desired_change: _Goal
    reference_tolerance: float
    minimum_improvement: float
    status: _RescueStatus
    affected_vs_reference: FunctionalChange | None
    double_vs_reference: FunctionalChange | None
    improvement: FunctionalChange | None
    epistasis: FunctionalChange | None
    probe_only_change: FunctionalChange | None
    probe_only_tolerance: float | None
    probe_only_requirement: _Requirement | None


def map_mutation_hypothesis(
    mechanism: StateSiteMechanism,
    *,
    reference_construct: str,
    residues_by_group: Mapping[int, ResidueIdentity],
) -> MutationMechanismHypothesis:
    """Label modeled site sources and tested route masks for assay comparison.

    The caller maps the mechanism's original preferred group indices to
    residue identities in the declared reference construct's numbering scheme. Keep
    unavailable labels and retain the prepared receptor and site identities.
    """
    _text(reference_construct, "reference construct")
    source_losses = {
        row.preferred_group: row.score_loss for row in mechanism.residue_sensitivity
    }
    masks = (
        {row.group for row in mechanism.communication.perturbations}
        if mechanism.communication is not None
        else set()
    )
    residues, missing = [], []
    for group in sorted(source_losses.keys() | masks):
        residue = residues_by_group.get(group)
        if residue is None:
            missing.append(group)
            continue
        roles = tuple(
            role
            for role, groups in (("site_source", source_losses), ("route_mask", masks))
            if group in groups
        )
        residues.append(
            MechanismResidue(group, residue, roles, source_losses.get(group))
        )
    if len({_position(row.residue) for row in residues}) != len(residues):
        raise ValueError("modeled groups must map to distinct residue positions")
    receptor = mechanism.receptor
    return MutationMechanismHypothesis(
        mechanism.site.site_id,
        reference_construct,
        receptor.source_id,
        receptor.assembly,
        receptor.structure_index,
        receptor.chemical_state,
        tuple(residues),
        tuple(missing),
    )


def _link_substitutions(reference, variant, hypothesis):
    links = {}
    if hypothesis is not None:
        if hypothesis.reference_construct != reference.reference_construct:
            raise ValueError(
                "the mechanism and assay must identify the same reference construct"
            )
        if hypothesis.site_id != reference.modulation.assay.site_id:
            raise ValueError("the mechanism and assay must identify the same site")
        links = {_position(row.residue): row for row in hypothesis.residues}
    evidence = []
    for substitution in variant.substitutions:
        link = links.get(_position(substitution.residue))
        if link is not None and link.residue != substitution.residue:
            raise ValueError(
                "the substitution and mechanism must agree on the reference residue"
            )
        evidence.append(SubstitutionEvidence(substitution, link))
    return tuple(evidence)


def _match_variant_context(reference, variant, reference_assay, variant_assay):
    if reference.substitutions or not variant.substitutions:
        raise ValueError("supply a reference construct and an observed variant")
    if reference.reference_construct != variant.reference_construct:
        raise ValueError("assays must identify the same reference construct")
    if reference_assay != replace(variant_assay, target=reference_assay.target):
        raise ValueError(
            "variants require the same endpoint, probe, intervention, conditions, unit and site"
        )


def _match_variant_assay(reference, variant):
    baseline, changed = reference.modulation, variant.modulation
    _match_variant_context(reference, variant, baseline.assay, changed.assay)
    return baseline, changed


def compare_mutation_modulation(
    reference: FunctionalVariant,
    variant: FunctionalVariant,
    *,
    neutral_margin: float,
    desired_change: _Goal | None = None,
    hypothesis: MutationMechanismHypothesis | None = None,
) -> MutationModulationComparison:
    """Compare an observed variant with its reference construct.

    Use results from ``assess_functional_modulation`` on a common endpoint
    scale. Match the probe and intervention including their levels, conditions,
    unit and site. Differences are variant minus reference. Report the change
    in the signed modulation, basal readout and probe effect without the
    intervention. Bounds must jointly cover the constituent observations.

    ``neutral_margin`` applies to all differences in the common endpoint
    unit. ``desired_change`` optionally declares an increase or decrease in
    signed modulation as the goal. Basal and probe changes provide functional
    context. A mechanism hypothesis links measured substitutions by exact
    reference residue identity and the declared site ID.
    """
    baseline, changed = _match_variant_assay(reference, variant)
    margin = _neutral_margin(neutral_margin)
    if desired_change not in (None, "increase", "decrease"):
        raise ValueError("desired change must be increase or decrease")
    substitutions = _link_substitutions(reference, variant, hypothesis)
    effect = _difference(changed.modulation, baseline.modulation)
    basal = _difference(changed.basal, baseline.basal)
    probe = _difference(changed.probe_effect, baseline.probe_effect)
    direction = _direction(effect, margin)
    alignment = None
    if desired_change is not None:
        if direction in ("increased", "decreased"):
            desired_direction = (
                "increased" if desired_change == "increase" else "decreased"
            )
            alignment = (
                "toward_goal" if direction == desired_direction else "away_from_goal"
            )
        else:
            alignment = direction
    return MutationModulationComparison(
        reference,
        variant,
        effect,
        basal,
        probe,
        margin,
        direction,
        _direction(basal, margin),
        _direction(probe, margin),
        desired_change,
        alignment,
        hypothesis,
        substitutions,
    )


def _validate_mutation_cycle(reference, first, second, double):
    singles = first.substitutions + second.substitutions
    if (
        len(first.substitutions) != 1
        or len(second.substitutions) != 1
        or len({_position(item.residue) for item in singles}) != 2
        or set(double.substitutions) != set(singles)
    ):
        raise ValueError(
            "supply two distinct single substitutions and their exact double"
        )
    if (
        len(
            {
                item.modulation.assay.target
                for item in (reference, first, second, double)
            }
        )
        != 4
    ):
        raise ValueError("the four constructs in the epistasis cycle must be distinct")


def _departure_from_additivity(observed_addition, added_single, reference):
    return _difference(observed_addition, _difference(added_single, reference))


def _cycle_credit(operation, variants, response, *, assess_epistasis):
    arms = (
        (response,)
        if response in ("probe_only", "combined")
        else ("probe_only", "combined")
    )
    if response == "modulation":
        arms += ("basal", "intervention_only")
    sources = data_sources(
        (getattr(item.modulation, arm) for item in variants for arm in arms), (LACI,)
    )
    if assess_epistasis:
        return record(
            operation,
            (EPISTASIS, "pairwise nonadditivity relative to a fixed reference"),
            sources=sources,
        )
    if sources or operation == "assess_mutation_epistasis":
        return record(operation, sources=sources)
    return {}


def assess_mutation_epistasis(
    reference: FunctionalVariant,
    first: FunctionalVariant,
    second: FunctionalVariant,
    double: FunctionalVariant,
    *,
    neutral_margin: float,
    desired_change: _Goal | None = None,
    hypothesis: MutationMechanismHypothesis | None = None,
    response: str = "modulation",
) -> MutationEpistasis:
    """Compare two single mutants and their exact double on the assay scale.

    The additive expectation is ``first + second - reference`` on ``response``.
    Select modulation (default), intervention_at_fixed_probe, probe_only or
    combined. Direct endpoints do not require or fabricate other assay arms.
    Their nonadditivity is not by itself evidence for allosteric modulation.
    Epistasis is ``double - first - second + reference``. Each construct
    contributes once to its bounds. Retain partial comparisons and both
    observed effects of adding one substitution to the other single mutant.
    """
    if response not in (
        "modulation",
        "intervention_at_fixed_probe",
        "probe_only",
        "combined",
    ):
        raise ValueError("unsupported epistasis response")
    _validate_mutation_cycle(reference, first, second, double)
    first_effect, second_effect, double_effect = (
        compare_mutation_modulation(
            reference,
            item,
            neutral_margin=neutral_margin,
            desired_change=desired_change,
            hypothesis=hypothesis,
        )
        for item in (first, second, double)
    )
    base, a, b, ab = (
        getattr(item.modulation, response)
        for item in (reference, first, second, double)
    )
    add_a, add_b = _difference(ab, b), _difference(ab, a)
    departure = _departure_from_additivity(add_b, b, base)
    return MutationEpistasis(
        first_effect,
        second_effect,
        double_effect,
        _difference(a, _difference(base, b)),
        departure,
        _direction(departure, first_effect.neutral_margin),
        add_a,
        add_b,
        response,
        attribution=_cycle_credit(
            "assess_mutation_epistasis",
            (reference, first, second, double),
            response,
            assess_epistasis=departure is not None,
        ),
    )


def _directional_requirement(effect, direction, minimum) -> _Requirement:
    if effect is None or effect.bounds is None:
        return "unresolved"
    lower, upper = effect.bounds
    if direction == "decrease":
        lower, upper = -upper, -lower
    if lower > minimum:
        return "met"
    if upper <= minimum:
        return "failed"
    return "unresolved"


def _within_tolerance(effect, tolerance) -> _Requirement:
    direction = _direction(effect, tolerance)
    if direction == "within_margin":
        return "met"
    if direction in ("increased", "decreased"):
        return "failed"
    return "unresolved"


def _rescue_status(
    affected, double, improvement, desired_change, tolerance, minimum
) -> _RescueStatus:
    loss = "decrease" if desired_change == "increase" else "increase"
    deficit = _directional_requirement(affected, loss, tolerance)
    if deficit == "failed":
        return "no_deficit"
    if deficit == "unresolved":
        return "unresolved"
    recovery = _directional_requirement(improvement, desired_change, minimum)
    if recovery == "failed":
        return "no_improvement"
    if recovery == "unresolved":
        return "unresolved"
    difference = _direction(double, tolerance)
    if difference == "within_margin":
        return "restored"
    if difference == ("increased" if loss == "increase" else "decreased"):
        return "partial"
    if difference in ("increased", "decreased"):
        return "overcorrected"
    return "unresolved"


def assess_mutation_rescue(
    reference: FunctionalVariant,
    affected: FunctionalVariant,
    suppressor: FunctionalVariant,
    double: FunctionalVariant,
    *,
    desired_change: _Goal,
    reference_tolerance: float,
    minimum_improvement: float = 0.0,
    response: _RescueResponse = "modulation",
    probe_only_tolerance: float | None = None,
) -> MutationRescue:
    """Evaluate how adding an observed substitution recovers allosteric response.

    Compare the affected single mutant, proposed suppressor alone and exact
    double with the same reference and assay. Select four-arm net modulation
    or the two-arm intervention contrast at a fixed probe. Evaluate the
    deficit and improvement in the declared direction. Restoration requires
    an affected response outside the reference tolerance on the deficient
    side, improvement beyond the minimum and a double within that tolerance.
    Partial rescue remains deficient and overcorrection crosses to the
    opposite side. All thresholds use the original endpoint unit.

    Bounds must jointly enclose the observations for the intended uncertainty
    interpretation. Unbounded or missing effects cannot resolve a requirement.
    The suppressor-alone response is needed for epistasis. Direct recovery
    can be determined with the reference, affected single and double.
    The optional probe-only tolerance separately checks response without
    the intervention. This check can qualify a recovered response when
    unmodulated function needs to be preserved.
    """
    if desired_change not in ("increase", "decrease"):
        raise ValueError("desired change must be increase or decrease")
    if response not in ("modulation", "intervention_at_fixed_probe"):
        raise ValueError("response must be modulation or intervention_at_fixed_probe")
    tolerance = _neutral_margin(reference_tolerance)
    minimum = _neutral_margin(minimum_improvement)
    probe_tolerance = (
        None if probe_only_tolerance is None else _neutral_margin(probe_only_tolerance)
    )
    _validate_mutation_cycle(reference, affected, suppressor, double)
    for variant in (affected, suppressor, double):
        _match_variant_assay(reference, variant)
    base, first, second, both = (
        getattr(variant.modulation, response)
        for variant in (reference, affected, suppressor, double)
    )
    deficit = _difference(first, base)
    remaining = _difference(both, base)
    improvement = _difference(both, first)
    probe_only_change = _difference(
        double.modulation.probe_only, reference.modulation.probe_only
    )
    requirement = (
        None
        if probe_tolerance is None
        else _within_tolerance(probe_only_change, probe_tolerance)
    )
    departure = _departure_from_additivity(improvement, second, base)
    return MutationRescue(
        reference=reference,
        affected=affected,
        suppressor=suppressor,
        double=double,
        response=response,
        desired_change=desired_change,
        reference_tolerance=tolerance,
        minimum_improvement=minimum,
        status=_rescue_status(
            deficit, remaining, improvement, desired_change, tolerance, minimum
        ),
        affected_vs_reference=deficit,
        double_vs_reference=remaining,
        improvement=improvement,
        epistasis=departure,
        probe_only_change=probe_only_change,
        probe_only_tolerance=probe_tolerance,
        probe_only_requirement=requirement,
        attribution=_cycle_credit(
            "assess_mutation_rescue",
            (reference, affected, suppressor, double),
            response,
            assess_epistasis=departure is not None,
        ),
    )
