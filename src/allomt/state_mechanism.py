"""Explain a state design candidate with fixed controls and communication routes."""

from collections.abc import Mapping
from dataclasses import dataclass, replace
from statistics import fmean

from .communication import (
    CommunicationAnalysis,
    CommunicationModel,
    compare_communication_routes,
)
from .site_assessment import ReceptorContext
from .state_design import StateDesignPriorities, StateDesignSite
from .state_residue_controls import StateResidueContrast, StateResidueSourceContrasts


@dataclass(frozen=True)
class SiteResidueSensitivity:
    """Counterfactual score when one modeled source is omitted from the average."""

    preferred_atom: int
    preferred_group: int
    contrasts_without: tuple[StateResidueContrast, ...]
    score_without: float | None
    score_loss: float | None


@dataclass(frozen=True)
class StateSiteMechanism:
    """Fixed-control sensitivity and matched route evidence for an original site."""

    site: StateDesignSite
    receptor: ReceptorContext
    functional_atoms: tuple[int, ...]
    paired_score: float
    control_sets: dict[int, tuple[int, ...]]
    source_contrasts: tuple[StateResidueSourceContrasts, ...]
    residue_sensitivity: tuple[SiteResidueSensitivity, ...]
    communication: CommunicationAnalysis | None
    communication_labels: dict[str, tuple[str, str]]
    missing_communication_configurations: dict[str, tuple[str, ...]]


def _without_source(atom, group, observations, score):
    rows = []
    for row in observations:
        retained = tuple(
            source for source in row.sources if source.preferred_atom != atom
        )
        if retained:
            observed = fmean(source.site_change for source in retained)
            expected = fmean(source.control_change for source in retained)
            rows.append(
                StateResidueContrast(
                    row.alternative_state,
                    row.configuration,
                    observed,
                    expected,
                    observed - expected,
                )
            )
    without = min((row.excess_change for row in rows), default=None)
    return SiteResidueSensitivity(
        atom, group, tuple(rows), without, None if without is None else score - without
    )


def _communication_models(paired, models, required_nodes):
    preferred = paired.preferred_state
    if models.keys() - paired.receptors.keys():
        raise ValueError("communication models must identify compared receptor states")
    missing = {
        state: tuple(
            config
            for config in paired.common_configurations
            if config not in models.get(state, {})
        )
        for state in paired.receptors
    }
    common = tuple(
        config
        for config in paired.common_configurations
        if all(config not in unavailable for unavailable in missing.values())
    )
    aligned, labels = {}, {}
    for state, receptor in paired.receptors.items():
        inverse = {
            target: source
            for source, target in paired.alternative_atom_maps.get(state, {}).items()
        }
        for config in common:
            model = models[state][config]
            if model.receptor != receptor:
                raise ValueError(
                    "communication models must use the same prepared receptors as the design analysis"
                )
            try:
                atoms = (
                    tuple(model.node_atoms)
                    if state == preferred
                    else tuple(inverse[atom] for atom in model.node_atoms)
                )
            except KeyError as error:
                raise ValueError(
                    "communication atoms must have a preferred-state correspondence"
                ) from error
            if (
                model.reference_atoms is not None
                and tuple(model.reference_atoms) != atoms
            ):
                raise ValueError(
                    "communication correspondence differs from the design atom map"
                )
            if required_nodes - set(atoms):
                raise ValueError(
                    "communication models must cover the scored site and functional nodes"
                )
            label = str(len(labels) + 1)
            aligned[label] = replace(model, reference_atoms=atoms)
            labels[label] = (state, config)
    return aligned, labels, missing


def explain_state_design_site(
    design: StateDesignPriorities,
    *,
    site_id: str,
    communication_models: Mapping[str, Mapping[str, CommunicationModel]],
    graph_backend,
    max_paths: int = 5,
    min_abs_correlation: float = 0.0,
) -> StateSiteMechanism:
    """Explain a candidate or comparator with a complete paired residue score.

    Build the design with ``record_source_contrasts=True``. Recalculate the
    conservative paired score after leaving each modeled site source out of
    the mean. Retain the previous state pairs and matched control medians for
    every remaining source. Positive loss indicates that dropping the source
    lowers the score. The result uses original preferred atom and group indices.

    Supply contact and correlation models by state and PRS configuration.
    Compare only configurations available in every state, with the design
    atom correspondence and the exact modeled site and functional endpoints.
    ``communication_labels`` maps route configuration IDs to state and PRS
    labels. Test each proposed interior mask in every graph with a baseline
    path. A single-source site has no leave-one-out score. An empty shared
    graph cohort preserves the sensitivity result and missing configurations.
    """
    site = next((site for site in design.sites if site.site_id == site_id), None)
    if site is None:
        raise KeyError(f"design has no site {site_id!r}")
    score = site.scores["residue_selectivity"]
    if score is None or site.projection is None:
        raise ValueError("the site needs a complete paired residue score")
    paired = design.residue_matched
    observations = paired.source_contrasts.get(site_id)
    if not observations:
        raise ValueError("build the design with record_source_contrasts=True")
    matched = next(item for item in paired.sites if item.site_id == site_id)
    preferred = paired.preferred_state
    receptor = paired.receptors[preferred]
    sources = site.projection.state_sources[preferred]
    functional = paired.functional_receivers[preferred]
    sensitivity = tuple(
        _without_source(atom, group, observations, score)
        for atom, group in zip(
            sources, site.projection.shared_preferred_groups, strict=True
        )
    )
    models, labels, missing = _communication_models(
        paired, communication_models, set(sources).union(functional)
    )
    communication = (
        compare_communication_routes(
            models,
            reference=receptor,
            site_id=site_id,
            site_atoms=sources,
            functional_atoms=functional,
            graph_backend=graph_backend,
            max_paths=max_paths,
            min_abs_correlation=min_abs_correlation,
            mask_across_configurations=True,
        )
        if models
        else None
    )
    return StateSiteMechanism(
        site,
        receptor,
        functional,
        score,
        matched.control_sets,
        observations,
        sensitivity,
        communication,
        labels,
        missing,
    )
