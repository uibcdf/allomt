"""Select tested modulator concentrations against multiple receptor goals."""

from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from typing import Literal

from .allosteric_selection import (
    AllostericCandidateDecision,
    AllostericCandidateEvidence,
    AllostericDesignObjective,
    _functional_assay_match,
    select_allosteric_candidates,
)
from .conformational_design import (
    ConformationalDesignEvidence,
    EvidenceMatch,
    KineticDesignEvidence,
)
from .conformational_selection import ConformationalDesignObjective
from .functional_design import (
    _ASSAY_FIELDS,
    FunctionalCandidateDecision,
    _criterion_range,
    _Reason,
    _selection_status,
    _Status,
    _threshold_decision,
    select_functional_candidates,
)
from .functional_dose_profile import FunctionalDoseProfile, _concentration
from .functional_modulation import FunctionalAssay, FunctionalReadout, _text
from .functional_selectivity import (
    FunctionalContext,
    FunctionalSelectivityContrastDecision,
    FunctionalSelectivityCriterion,
    select_functional_candidates_across_contexts,
)


@dataclass(frozen=True)
class FixedProbeResponseObjective:
    """Required range for a reported response under one fixed probe condition."""

    target: str
    endpoint: str
    probe: str
    conditions: str
    unit: str
    minimum: float | None = None
    maximum: float | None = None

    def __post_init__(self):
        for name in _ASSAY_FIELDS:
            _text(getattr(self, name), name)
        low, high = _criterion_range(self.minimum, self.maximum)
        object.__setattr__(self, "minimum", low)
        object.__setattr__(self, "maximum", high)


@dataclass(frozen=True)
class FixedProbeDoseProfile:
    """Reported functional readouts at exact modulator doses with the same probe.

    The assay declares the readout and the probe condition. For example, a study
    can supply the response at receptor-specific glutamate EC20 in its original
    normalization. The concentrations index the named intervention alone.
    """

    assay: FunctionalAssay
    concentration_unit: str
    responses: Mapping[float, FunctionalReadout]

    def __post_init__(self):
        if not isinstance(self.assay, FunctionalAssay):
            raise TypeError("a fixed-probe profile requires a FunctionalAssay")
        _text(self.concentration_unit, "modulator concentration unit")
        responses = {}
        for dose, response in self.responses.items():
            dose = _positive_dose(dose)
            if dose in responses:
                raise ValueError("a fixed-probe profile requires unique doses")
            if not isinstance(response, FunctionalReadout):
                raise TypeError(
                    "fixed-probe responses require FunctionalReadout records"
                )
            if response.unit != self.assay.unit:
                raise ValueError("fixed-probe responses must use the assay unit")
            responses[dose] = response
        object.__setattr__(self, "responses", responses)


_Context = FunctionalContext | FixedProbeResponseObjective
_Profile = FunctionalDoseProfile | FixedProbeDoseProfile
_StateEvidence = ConformationalDesignEvidence | KineticDesignEvidence


def _positive_dose(value):
    dose = _concentration(value, "modulator")
    if dose == 0:
        raise ValueError("modulator concentrations must be positive")
    return dose


def _at_dose(context, dose):
    objective = context.objective
    criteria = tuple(
        row for row in objective.criteria if row.intervention_concentration == dose
    )
    return replace(context, objective=replace(objective, criteria=criteria))


class _ObjectiveMap(dict):
    """Read-only snapshot that dataclasses.asdict can traverse for JSON replay."""

    __slots__ = ()

    def _read_only(self, *args, **kwargs):
        raise TypeError(
            "dose objective mappings are read-only, replace the objective instead"
        )

    __setitem__ = __delitem__ = __ior__ = _read_only
    clear = pop = popitem = setdefault = update = _read_only

    def __reduce__(self):
        # Copies reconstruct from the entries in one step without item assignment.
        return type(self), (dict(self),)


@dataclass(frozen=True)
class AllostericDoseObjective:
    """Declared concentrations and required target and comparator contexts.

    Contexts and target states are read-only snapshots. Use dataclasses.replace
    to define a new objective and rescore the profiles after any change.
    """

    target_context: str
    concentrations: tuple[float, ...]
    concentration_unit: str
    contexts: Mapping[str, _Context]
    selectivity_criteria: tuple[FunctionalSelectivityCriterion, ...] = ()
    target_states: Mapping[float, ConformationalDesignObjective] = field(
        default_factory=dict
    )

    def __post_init__(self):
        _text(self.target_context, "target context")
        _text(self.concentration_unit, "modulator concentration unit")
        doses = tuple(_positive_dose(value) for value in self.concentrations)
        if not doses or len(doses) != len(set(doses)):
            raise ValueError("declare one or more unique modulator concentrations")

        contexts = _ObjectiveMap(self.contexts)
        if self.target_context not in contexts or len(contexts) < 2:
            raise ValueError("declare a target and at least one comparator context")
        functional_contexts = {}
        for name, context in contexts.items():
            _text(name, "context label")
            if isinstance(context, FixedProbeResponseObjective):
                continue
            if not isinstance(context, FunctionalContext):
                raise TypeError(
                    "each context requires a functional or fixed-probe objective"
                )
            objective = context.objective
            if objective.concentration_unit != self.concentration_unit:
                raise ValueError("use the declared concentration unit in every context")
            if {row.intervention_concentration for row in objective.criteria} != set(
                doses
            ):
                raise ValueError(
                    "declare functional criteria at every tested concentration"
                )
            functional_contexts[name] = context

        contrasts = tuple(self.selectivity_criteria)
        for criterion in contrasts:
            if not isinstance(criterion, FunctionalSelectivityCriterion):
                raise TypeError("contrasts require FunctionalSelectivityCriterion")
            if criterion.intervention_concentration not in doses:
                raise ValueError("contrast concentration must be on the tested grid")
            if (
                not {criterion.preferred_context, criterion.comparison_context}
                <= functional_contexts.keys()
            ):
                raise ValueError(
                    "contrasts require two calibrated functional dose-profile contexts"
                )
        if contrasts:
            select_functional_candidates_across_contexts(
                {}, contexts=functional_contexts, selectivity_criteria=contrasts
            )

        target_states = {}
        for dose, state in self.target_states.items():
            dose = _positive_dose(dose)
            if dose not in doses or dose in target_states:
                raise ValueError(
                    "declare one conformational objective per tested concentration"
                )
            target = contexts[self.target_context]
            if not isinstance(target, FunctionalContext):
                raise ValueError(
                    "joint evidence requires a target functional dose-profile context"
                )
            AllostericDesignObjective(_at_dose(target, dose).objective, state)
            target_states[dose] = state

        object.__setattr__(self, "concentrations", doses)
        object.__setattr__(self, "contexts", contexts)
        object.__setattr__(self, "selectivity_criteria", contrasts)
        object.__setattr__(self, "target_states", _ObjectiveMap(target_states))


@dataclass(frozen=True)
class FixedProbeResponseDecision:
    """Observed response and threshold decision for one reported dose."""

    status: _Status
    reason: _Reason | Literal["missing_concentration"]
    observation: FunctionalReadout | None


@dataclass(frozen=True)
class AllostericDoseDecision:
    """Functional and optional joint target decisions at one concentration."""

    concentration: float
    status: _Status
    contexts: dict[str, FunctionalCandidateDecision | FixedProbeResponseDecision | None]
    contrasts: tuple[FunctionalSelectivityContrastDecision, ...]
    joint_target: AllostericCandidateDecision | None


@dataclass(frozen=True)
class AllostericDoseCandidate:
    """One compound's tested concentrations with its original assay profiles."""

    candidate_id: str
    profiles: dict[str, _Profile]
    matches: dict[str, EvidenceMatch]
    doses: tuple[AllostericDoseDecision, ...]

    @property
    def eligible_concentrations(self) -> tuple[float, ...]:
        """Return tested concentrations meeting every requirement, in input order."""
        return tuple(row.concentration for row in self.doses if row.status == "meets")


@dataclass(frozen=True)
class AllostericDoseSelection:
    """Selectivity decisions across a declared concentration grid."""

    objective: AllostericDoseObjective
    candidates: tuple[AllostericDoseCandidate, ...]

    @property
    def selected(self) -> tuple[str, ...]:
        """Return compounds with at least one eligible tested concentration."""
        return tuple(
            row.candidate_id for row in self.candidates if row.eligible_concentrations
        )


def _profile_match(compound, profile, context, unit):
    if profile is None:
        return EvidenceMatch("missing")
    if isinstance(context, FixedProbeResponseObjective):
        if not isinstance(profile, FixedProbeDoseProfile):
            return EvidenceMatch("incompatible", ("measurement_kind",))
        return _functional_assay_match(compound, profile, context, unit)
    if not isinstance(profile, FunctionalDoseProfile):
        return EvidenceMatch("incompatible", ("measurement_kind",))
    return _functional_assay_match(compound, profile, context.objective, unit)


def _functional_decisions(compound, contexts, profiles, contrasts):
    if len(contexts) > 1:
        result = select_functional_candidates_across_contexts(
            {compound: profiles}, contexts=contexts, selectivity_criteria=contrasts
        ).decisions[0]
        return result.contexts, result.contrasts
    decisions = dict.fromkeys(contexts)
    for name, profile in profiles.items():
        result = select_functional_candidates(
            {compound: profile}, objective=contexts[name].objective
        )
        decisions[name] = result.decisions[0]
    return decisions, ()


def _fixed_probe_decision(profile, context, dose):
    observation = profile.responses.get(dose)
    if observation is None:
        return FixedProbeResponseDecision("unresolved", "missing_concentration", None)
    status, reason = _threshold_decision(context, observation)
    return FixedProbeResponseDecision(status, reason, observation)


def _dose_decision(compound, objective, dose, profiles, states, matches):
    contexts = objective.contexts
    decisions = dict.fromkeys(contexts)
    functional = {
        name: _at_dose(context, dose)
        for name, context in contexts.items()
        if isinstance(context, FunctionalContext)
    }
    compatible = {
        name: profiles[name]
        for name, match in matches.items()
        if match.status == "compatible"
    }
    functional_profiles = {
        name: compatible[name] for name in functional if name in compatible
    }
    contrasts = tuple(
        row
        for row in objective.selectivity_criteria
        if row.intervention_concentration == dose
    )
    decisions_at_dose, contrast_decisions = _functional_decisions(
        compound, functional, functional_profiles, contrasts
    )
    decisions.update(decisions_at_dose)
    for name, profile in compatible.items():
        if name not in functional:
            decisions[name] = _fixed_probe_decision(profile, contexts[name], dose)
    statuses = [
        "unresolved" if result is None else result.status
        for result in decisions.values()
    ]
    statuses.extend(row.status for row in contrast_decisions)
    joint = None
    if dose in objective.target_states:
        target = objective.target_context
        profile = profiles.get(target)
        joint = select_allosteric_candidates(
            {
                compound: AllostericCandidateEvidence(
                    functional=profile
                    if isinstance(profile, FunctionalDoseProfile)
                    else None,
                    conformational=states.get(dose),
                )
            },
            objective=AllostericDesignObjective(
                functional[target].objective, objective.target_states[dose]
            ),
        ).decisions[0]
        statuses.append(joint.status)
    return AllostericDoseDecision(
        dose, _selection_status(statuses), decisions, contrast_decisions, joint
    )


def select_allosteric_doses(
    profiles: Mapping[str, Mapping[str, _Profile]],
    *,
    objective: AllostericDoseObjective,
    target_conformational: Mapping[str, Mapping[float, _StateEvidence]] | None = None,
) -> AllostericDoseSelection:
    """Select exact tested concentrations with target and comparator evidence.

    Supply one assay profile per compound and available context. Profiles retain
    the probe, endpoint, construct, normalization, units and interval evidence
    of the actual study. Declare every evaluated dose in the objective. A dose
    meets the objective when every required context and contrast meets its range,
    including any joint target objective at that dose. A definite failure takes
    precedence. Missing, mismatched and uncertain reports remain inspectable.

    A functional dose profile yields its declared contrast at exact probe and
    modulator concentrations. A fixed-probe profile supplies an observed
    endpoint at each modulator dose. This can be an assay-relative probe
    condition such as each receptor's EC20. Quantitative contrasts use the
    existing common-calibration check for net functional modulation.
    Eligibility applies to the tested points and the supplied uncertainty.
    """
    if not isinstance(objective, AllostericDoseObjective):
        raise TypeError("an allosteric dose objective is required")
    target_conformational = (
        {} if target_conformational is None else target_conformational
    )
    if target_conformational.keys() - profiles.keys():
        raise ValueError(
            "declare each compound that supplies target conformational evidence"
        )
    candidates = []
    for compound, source in profiles.items():
        _text(compound, "candidate ID")
        if source.keys() - objective.contexts.keys():
            raise ValueError("candidate profiles must use declared context names")
        if any(
            not isinstance(profile, (FunctionalDoseProfile, FixedProbeDoseProfile))
            for profile in source.values()
        ):
            raise TypeError("supply functional dose or fixed-probe dose profiles")
        states = target_conformational.get(compound, {})
        if states.keys() - objective.target_states.keys():
            raise ValueError(
                "target conformational evidence requires a declared dose objective"
            )
        matches = {
            name: _profile_match(
                compound, source.get(name), context, objective.concentration_unit
            )
            for name, context in objective.contexts.items()
        }
        doses = tuple(
            _dose_decision(compound, objective, dose, source, states, matches)
            for dose in objective.concentrations
        )
        candidates.append(
            AllostericDoseCandidate(compound, dict(source), matches, doses)
        )
    return AllostericDoseSelection(objective, tuple(candidates))
