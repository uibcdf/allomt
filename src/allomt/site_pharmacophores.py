"""Connect assessed allosteric sites to receptor-derived pharmacophores."""

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from .ensemble_site_selection import (
    EnsemblePocketFootprint,
    EnsembleSiteDecision,
    EnsembleSiteSelection,
)
from .site_assessment import (
    ReceptorContext,
    SiteAssessment,
    SiteResponse,
    _atoms,
    _index,
)


@dataclass(frozen=True)
class SiteFeatureInventory:
    """Native receptor features associated with a particular mechanical assessment."""

    assessment: SiteAssessment
    site: SiteResponse
    inventory: Mapping[str, Any]


@dataclass(frozen=True)
class EnsembleSiteFeatureInventory:
    """Native features linked to a selected site's observed pocket frame."""

    decision: EnsembleSiteDecision
    footprint: EnsemblePocketFootprint
    inventory: Mapping[str, Any]


def _feature_receptor(features):
    if isinstance(features, EnsembleSiteFeatureInventory):
        return features.footprint.receptor
    return features.assessment.receptor


@dataclass(frozen=True)
class SitePharmacophores:
    """Provider hypotheses and their mapped receptor and site evidence."""

    features: SiteFeatureInventory | EnsembleSiteFeatureInventory
    models: tuple[Any, ...]
    report: Mapping[str, Any]
    complete: bool

    @property
    def receptor(self) -> ReceptorContext:
        """Prepared receptor and original frame used to capture the features."""
        return _feature_receptor(self.features)

    @property
    def site_id(self) -> str:
        """Scientific site identity shared across observations of a pocket."""
        if isinstance(self.features, EnsembleSiteFeatureInventory):
            return self.features.decision.evidence.site_id
        return self.features.site.site_id


def _validate_context(record, receptor, description):
    frame = _index(record["structure_index"], "structure_index")
    if (
        frame != receptor.structure_index
        or record["chemical_state"] != receptor.chemical_state
    ):
        raise ValueError(
            f"{description} must refer to the assessed frame and chemical state"
        )


def _validate_inventory(inventory, receptor, site_atoms):
    size = len(receptor.atom_groups)
    _validate_context(inventory, receptor, "feature inventory")
    selected = set(site_atoms)
    atoms = _atoms(inventory["selected_atom_indices"], "feature selection", size)
    if set(atoms) != selected:
        raise ValueError(
            "feature inventory must preserve the assessed receptor atom selection"
        )
    for record in inventory["features"]:
        participants = _atoms(record["atom_indices"], "feature atoms", size)
        if not set(participants) <= selected:
            raise ValueError(
                "all feature atoms must belong to the assessed receptor selection"
            )


def _capture(molecular_system, receptor, site_atoms, capture, families):
    inventory = capture(
        molecular_system,
        selection=list(site_atoms),
        structure_index=receptor.structure_index,
        chemical_state=receptor.chemical_state,
        features=families,
    )
    _validate_inventory(inventory, receptor, site_atoms)
    return inventory


def capture_site_features(
    molecular_system: Any,
    assessment: SiteAssessment,
    *,
    site_id: str,
    source_id: str,
    capture: Callable[..., Mapping[str, Any]],
    families: Sequence[str],
) -> SiteFeatureInventory:
    """Capture a site's receptor features with ``pharmacophoremt.modeler.get_features``.

    Pass the unchanged prepared molecular system and its caller-declared
    ``source_id``. The captured selection uses the original site atoms, frame
    and chemical state, including site atoms outside the mechanical model.
    The provider checks chemical preparation and returns native quantities.
    """
    receptor = assessment.receptor
    if source_id != receptor.source_id:
        raise ValueError("source_id must identify the receptor used for the assessment")
    site = next((site for site in assessment.sites if site.site_id == site_id), None)
    if site is None:
        raise KeyError(f"assessment has no site {site_id!r}")
    inventory = _capture(molecular_system, receptor, site.site_atoms, capture, families)
    return SiteFeatureInventory(assessment, site, inventory)


def capture_ensemble_site_features(
    molecular_system: Any,
    selection: EnsembleSiteSelection,
    *,
    site_id: str,
    source_id: str,
    structure_index: int,
    capture: Callable[..., Mapping[str, Any]],
    families: Sequence[str],
) -> EnsembleSiteFeatureInventory:
    """Capture native features from an eligible pocket in the preferred cohort.

    Pass the same prepared receptor used for the observations, its source ID
    and the original frame index. The configured provider receives the exact
    pocket atom selection and chemical state for that frame.
    """
    decision = selection.decisions[site_id]
    if decision.status != "meets":
        raise ValueError("site must meet the ensemble design objective")
    frame = _index(structure_index, "structure_index")
    footprint = next(
        (row for row in decision.handoffs if row.receptor.structure_index == frame),
        None,
    )
    if footprint is None or source_id != footprint.receptor.source_id:
        raise ValueError(
            "source and frame must identify an eligible pocket observation"
        )
    inventory = _capture(
        molecular_system, footprint.receptor, footprint.atom_indices, capture, families
    )
    return EnsembleSiteFeatureInventory(decision, footprint, inventory)


def generate_site_pharmacophores(
    features: SiteFeatureInventory | EnsembleSiteFeatureInventory,
    *,
    generate: Callable[[Mapping[str, Any]], Mapping[str, Any]],
) -> SitePharmacophores:
    """Generate mapped hypotheses with a configured ``from_receptor_features`` call.

    Bind the provider's profile, unit-bearing distances, radius and hypothesis
    budget to ``generate``. The result preserves native models, the generation
    report and its completeness, including empty and truncated enumerations.
    """
    inventory = features.inventory
    receptor = _feature_receptor(features)
    if isinstance(features, EnsembleSiteFeatureInventory):
        site_atoms = features.footprint.atom_indices
    else:
        site_atoms = features.site.site_atoms
    _validate_inventory(inventory, receptor, site_atoms)
    generation = generate(inventory)
    models = tuple(generation["models"])
    selected = set(site_atoms)
    records = inventory["features"]
    for model in models:
        for interaction_site in model.interaction_sites:
            metadata = interaction_site.metadata
            _validate_context(metadata, receptor, "pharmacophore interaction site")
            atoms = set(
                _atoms(
                    metadata["atom_indices"],
                    "interaction atoms",
                    len(receptor.atom_groups),
                )
            )
            if not atoms <= selected:
                raise ValueError(
                    "pharmacophore interaction atoms must belong to the assessed site"
                )
            if interaction_site.feature_name != "excluded volume":
                index = _index(metadata["source_feature_index"], "source_feature_index")
                if index >= len(records) or atoms != set(
                    records[index]["atom_indices"]
                ):
                    raise ValueError(
                        "pharmacophore interaction atoms must match the source feature"
                    )
    return SitePharmacophores(
        features, models, generation["report"], generation["complete"]
    )
