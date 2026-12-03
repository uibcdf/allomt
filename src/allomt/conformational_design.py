"""Assemble comparable population, affinity and functional evidence for design."""

from dataclasses import dataclass
from typing import Literal

from .functional_modulation import FunctionalModulation
from .functional_replicates import PairedFunctionalModulation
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
