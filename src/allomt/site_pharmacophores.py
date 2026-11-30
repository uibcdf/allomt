"""Connect assessed allosteric sites to receptor-derived pharmacophores."""

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from .site_assessment import SiteAssessment, SiteResponse, _atoms, _index


@dataclass(frozen=True)
class SiteFeatureInventory:
    """Native receptor features associated with a particular mechanical assessment."""

    assessment: SiteAssessment
    site: SiteResponse
    inventory: Mapping[str, Any]


@dataclass(frozen=True)
class SitePharmacophores:
    """Provider hypotheses and their mapped receptor and mechanical evidence."""

    features: SiteFeatureInventory
    models: tuple[Any, ...]
    report: Mapping[str, Any]
    complete: bool


def _validate_context(record, receptor, description):
    frame = _index(record["structure_index"], "structure_index")
    if (
        frame != receptor.structure_index
        or record["chemical_state"] != receptor.chemical_state
    ):
        raise ValueError(
            f"{description} must refer to the assessed frame and chemical state"
        )


def _validate_inventory(features):
    receptor = features.assessment.receptor
    size = len(receptor.atom_groups)
    inventory = features.inventory
    _validate_context(inventory, receptor, "feature inventory")
    selected = set(features.site.site_atoms)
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
    inventory = capture(
        molecular_system,
        selection=list(site.site_atoms),
        structure_index=receptor.structure_index,
        chemical_state=receptor.chemical_state,
        features=families,
    )
    features = SiteFeatureInventory(assessment, site, inventory)
    _validate_inventory(features)
    return features


def generate_site_pharmacophores(
    features: SiteFeatureInventory,
    *,
    generate: Callable[[Mapping[str, Any]], Mapping[str, Any]],
) -> SitePharmacophores:
    """Generate mapped hypotheses with a configured ``from_receptor_features`` call.

    Bind the provider's profile, unit-bearing distances, radius and hypothesis
    budget to ``generate``. The result preserves native models, the generation
    report and its completeness, including empty and truncated enumerations.
    """
    _validate_inventory(features)
    inventory = features.inventory
    generation = generate(inventory)
    models = tuple(generation["models"])
    receptor = features.assessment.receptor
    selected = set(features.site.site_atoms)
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
