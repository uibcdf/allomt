"""Assemble comparable conformational and allosteric evidence for design."""

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Literal

from .functional_modulation import FunctionalModulation
from .functional_replicates import PairedFunctionalModulation
from .state_kinetics import StateKineticShift
from .state_population import StatePopulationShift
from .thermodynamic_coupling import ThermodynamicCoupling

_FunctionalEvidence = FunctionalModulation | PairedFunctionalModulation
_MatchStatus = Literal["compatible", "incompatible", "incomplete", "missing"]


@dataclass(frozen=True)
class EvidenceMatch:
    """Compatibility of an optional observation with the declared design context."""

    status: _MatchStatus
    mismatches: tuple[str, ...] = ()
    missing: tuple[str, ...] = ()


@dataclass(frozen=True)
class ConformationalDesignEvidence:
    """A population comparison and its related affinity and functional evidence."""

    population: StatePopulationShift
    affinity: ThermodynamicCoupling | None
    functional: _FunctionalEvidence | None
    affinity_match: EvidenceMatch
    functional_match: EvidenceMatch


@dataclass(frozen=True)
class StateKineticEvidence:
    """A kinetic comparison and its match to the population design question."""

    comparison: StateKineticShift
    match: EvidenceMatch


@dataclass(frozen=True)
class KineticDesignEvidence:
    """The conformational design report with its supplied kinetic evidence."""

    design: ConformationalDesignEvidence
    kinetics: tuple[StateKineticEvidence, ...]


def _match(expected, observed, missing):
    mismatches = tuple(
        name for name, value in expected.items() if observed[name] != value
    )
    if mismatches:
        return EvidenceMatch("incompatible", mismatches, missing)
    return EvidenceMatch("incomplete" if missing else "compatible", missing=missing)


def _match_affinity(expected, temperature, affinity):
    if affinity is None:
        return EvidenceMatch("missing")
    if not isinstance(affinity, ThermodynamicCoupling):
        raise TypeError("affinity evidence must be a ThermodynamicCoupling")
    missing = ()
    if temperature is None:
        missing = ("temperature",)
    else:
        expected = {**expected, "temperature": temperature}
    if affinity.probe_path.coupling_free_energy is None:
        missing += ("probe_binding_contrast",)
    return _match(
        expected,
        {
            "target": affinity.context.target,
            "conditions": affinity.context.conditions,
            "probe": affinity.probe_path.ligand,
            "modulator": affinity.modulator_path.ligand,
            "temperature": affinity.context.temperature,
        },
        missing,
    )


def _match_functional(expected, functional):
    if functional is None:
        return EvidenceMatch("missing")
    if not isinstance(functional, (FunctionalModulation, PairedFunctionalModulation)):
        raise TypeError("functional evidence must be a functional modulation result")
    assay = functional.assay
    return _match(
        expected,
        {
            "target": assay.target,
            "conditions": assay.conditions,
            "probe": assay.probe,
            "modulator": assay.intervention,
        },
        ("functional_modulation",) if functional.modulation is None else (),
    )


def assemble_conformational_design_evidence(
    population: StatePopulationShift,
    *,
    affinity: ThermodynamicCoupling | None = None,
    functional: _FunctionalEvidence | None = None,
) -> ConformationalDesignEvidence:
    """Bring evidence to one declared design question on its respective scales.

    Match by explicit target, conditions, fixed probe and modulator identity.
    The conditions declare comparability of the construct, background and
    relevant exposures across assays. An affinity match also requires the same
    absolute temperature. A compatible affinity has its probe binding contrast.
    A compatible functional result has the four-arm modulation contrast.

    Matched identities with an unavailable contrast or required temperature are
    incomplete. Preserve missing and incompatible evidence with their statuses
    and the affected fields. Each result retains its source, scale and
    uncertainty decision.
    """
    if not isinstance(population, StatePopulationShift):
        raise TypeError("population evidence must be a StatePopulationShift")
    context = population.context
    expected = {
        "target": context.target,
        "conditions": context.conditions,
        "probe": context.probe,
        "modulator": population.modulator,
    }
    return ConformationalDesignEvidence(
        population,
        affinity,
        functional,
        _match_affinity(expected, context.temperature, affinity),
        _match_functional(expected, functional),
    )


def _kinetic_evidence(population, comparison):
    if not isinstance(comparison, StateKineticShift):
        raise TypeError("kinetic evidence must contain StateKineticShift results")
    context = population.context
    destination = comparison.context.destination
    kinetic_state = comparison.context.origin
    if destination is not None and destination.state == context.state:
        kinetic_state = destination

    shared_fields = ("target", "conditions", "probe", "state", "state_definition")
    missing = ()
    if (context.temperature is None) != (kinetic_state.temperature is None):
        missing = ("temperature",)
    else:
        shared_fields += ("temperature",)
    if comparison.change is None:
        missing += ("kinetic_contrast",)
    expected = {name: getattr(context, name) for name in shared_fields}
    expected["modulator"] = population.modulator
    observed = {name: getattr(kinetic_state, name) for name in shared_fields}
    observed["modulator"] = comparison.modulator
    return StateKineticEvidence(comparison, _match(expected, observed, missing))


def attach_state_kinetics(
    design: ConformationalDesignEvidence, *, kinetics: Iterable[StateKineticShift]
) -> KineticDesignEvidence:
    """Add supplied kinetic contrasts to a design question.

    A rate can match at either endpoint when its state definition and context
    agree with the design population. A dwell time matches its own state.
    Preserve the original transition direction, intervention and provenance,
    including any dependence of a kinetic estimate on the supplied populations.
    """
    if not isinstance(design, ConformationalDesignEvidence):
        raise TypeError("kinetic design evidence requires ConformationalDesignEvidence")
    return KineticDesignEvidence(
        design, tuple(_kinetic_evidence(design.population, shift) for shift in kinetics)
    )
