"""Interpret matched functional modulation in observed sequence variants."""

from collections.abc import Mapping
from dataclasses import dataclass, replace
from typing import Literal

from .functional_modulation import (
    FunctionalChange,
    FunctionalModulation,
    _difference,
    _direction,
    _finite,
    _text,
)
from .state_mechanism import StateSiteMechanism

_Direction = Literal[
    "increased", "decreased", "within_margin", "unresolved", "missing_conditions"
]
_Goal = Literal["increase", "decrease"]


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
        _text(self.reference_construct, "reference construct")
        substitutions = tuple(self.substitutions)
        if len({_position(item.residue) for item in substitutions}) != len(
            substitutions
        ):
            raise ValueError(
                "a construct may declare only one substitution per position"
            )
        is_reference = self.modulation.assay.target == self.reference_construct
        if is_reference == bool(substitutions):
            raise ValueError(
                "construct identity and substitutions must agree with the reference"
            )
        object.__setattr__(self, "substitutions", substitutions)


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
class MutationEpistasis:
    """Departure from an additive modulation model for two substitutions."""

    first_effect: MutationModulationComparison
    second_effect: MutationModulationComparison
    double_effect: MutationModulationComparison
    additive_modulation: FunctionalChange | None
    epistasis: FunctionalChange | None
    epistasis_direction: _Direction
    add_first_to_second: FunctionalChange | None
    add_second_to_first: FunctionalChange | None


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
    if reference.substitutions or not variant.substitutions:
        raise ValueError("supply a reference construct and an observed variant")
    if reference.reference_construct != variant.reference_construct:
        raise ValueError("assays must identify the same reference construct")
    baseline, changed = reference.modulation, variant.modulation
    if baseline.assay != replace(changed.assay, target=baseline.assay.target):
        raise ValueError(
            "variants require the same endpoint, probe, intervention, conditions, unit and site"
        )
    margin = _finite(neutral_margin, "neutral margin")
    if margin < 0:
        raise ValueError("neutral margin must be nonnegative")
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


def assess_mutation_epistasis(
    reference: FunctionalVariant,
    first: FunctionalVariant,
    second: FunctionalVariant,
    double: FunctionalVariant,
    *,
    neutral_margin: float,
    desired_change: _Goal | None = None,
    hypothesis: MutationMechanismHypothesis | None = None,
) -> MutationEpistasis:
    """Compare two single mutants and their exact double on the assay scale.

    The additive expectation is ``first + second - reference`` modulation.
    Epistasis is ``double - first - second + reference``. Each construct
    contributes once to its bounds. Retain partial comparisons and both
    observed effects of adding one substitution to the other single mutant.
    """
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
        item.modulation.modulation for item in (reference, first, second, double)
    )
    add_a, add_b = _difference(ab, b), _difference(ab, a)
    departure = _difference(add_b, second_effect.modulation_change)
    return MutationEpistasis(
        first_effect,
        second_effect,
        double_effect,
        _difference(a, _difference(base, b)),
        departure,
        _direction(departure, first_effect.neutral_margin),
        add_a,
        add_b,
    )
