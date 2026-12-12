"""Evaluate placed candidate poses against hypotheses from an assessed site."""

from collections.abc import Callable, Iterable, Mapping
from copy import deepcopy
from dataclasses import dataclass
from typing import Any, Protocol

from .site_assessment import _index
from .site_pharmacophores import SitePharmacophores


class _PoseEvaluator(Protocol):
    def evaluate(
        self,
        molecular_system: Any,
        *,
        selection: Any,
        structure_index: int,
        chemical_state: str | int,
        pose_id: str,
    ) -> Mapping[str, Any]: ...


@dataclass(frozen=True)
class CandidatePose:
    """A prepared ligand placement declared to use the supplied receptor frame."""

    candidate_id: str
    pose_id: str
    molecular_system: Any
    selection: Any = "all"
    structure_index: int = 0
    chemical_state: str | int = "reference"

    def __post_init__(self):
        for name in ("candidate_id", "pose_id"):
            identifier = getattr(self, name)
            if not isinstance(identifier, str) or not identifier.strip():
                raise ValueError(f"{name} must be a nonempty string")
        object.__setattr__(
            self, "structure_index", _index(self.structure_index, "structure_index")
        )


@dataclass(frozen=True)
class PoseEvaluation:
    """Native fit and assignment evidence for one pose and one hypothesis."""

    candidate_id: str
    pose_id: str
    hypothesis_id: str
    hypothesis_index: int
    result: Mapping[str, Any]


@dataclass(frozen=True)
class SitePoseEvaluations:
    """Evaluated pose pairs with the original site evidence and hypothesis coverage."""

    pharmacophores: SitePharmacophores
    pose_keys: tuple[tuple[str, str], ...]
    evaluations: tuple[PoseEvaluation, ...]


def _hypothesis_ids(pharmacophores):
    identities = tuple(
        model.metadata["generation"]["hypothesis_id"] for model in pharmacophores.models
    )
    declared = tuple(
        row["hypothesis_id"] for row in pharmacophores.report["hypotheses"]
    )
    if identities != declared or len(set(identities)) != len(identities):
        raise ValueError(
            "pharmacophore models must agree with the provider's hypothesis report"
        )
    return identities


def evaluate_site_poses(
    pharmacophores: SitePharmacophores,
    poses: Iterable[CandidatePose],
    *,
    receptor_source_id: str,
    receptor_structure_index: int,
    evaluator: Callable[[Any], _PoseEvaluator],
) -> SitePoseEvaluations:
    """Evaluate a finite batch with a configured PharmacophoreMT PoseEvaluator.

    All poses must already use the declared receptor coordinates. Each pose's
    structure index and chemical state select its own ligand input. Every
    supplied pose is evaluated once per available hypothesis in hypothesis-major
    order. The original generation report retains incomplete or empty coverage.
    Provider errors propagate with their native diagnostics. Native assignments
    and unit-bearing distances remain attached to each pair. The hypothesis
    index locates the receptor interaction metadata for each assignment's site
    index. The feature inventory retains the original assessment or the
    selected ensemble pocket and its frame.
    """
    receptor = pharmacophores.receptor
    frame = _index(receptor_structure_index, "receptor_structure_index")
    if receptor_source_id != receptor.source_id or frame != receptor.structure_index:
        raise ValueError("poses must use the assessed receptor source and frame")
    prepared = tuple(poses)
    keys = tuple((pose.candidate_id, pose.pose_id) for pose in prepared)
    if len(set(keys)) != len(keys):
        raise ValueError("each candidate and pose identifier pair must be unique")
    hypotheses = _hypothesis_ids(pharmacophores)
    if not prepared:
        return SitePoseEvaluations(pharmacophores, keys, ())
    evaluations = []
    for index, (model, hypothesis) in enumerate(
        zip(pharmacophores.models, hypotheses, strict=True)
    ):
        matcher = evaluator(model)
        for pose in prepared:
            record = matcher.evaluate(
                pose.molecular_system,
                selection=pose.selection,
                structure_index=pose.structure_index,
                chemical_state=pose.chemical_state,
                pose_id=pose.pose_id,
            )
            if (
                record["pose_id"] != pose.pose_id
                or record["structure_index"] != pose.structure_index
                or record["chemical_state"] != pose.chemical_state
            ):
                raise ValueError(
                    "provider evaluation must retain the candidate pose and state"
                )
            actual_hypothesis = record["model_metadata"]["generation"]["hypothesis_id"]
            if actual_hypothesis != hypothesis:
                raise ValueError(
                    "provider evaluation must retain the evaluated hypothesis"
                )
            evaluations.append(
                PoseEvaluation(
                    pose.candidate_id, pose.pose_id, hypothesis, index, deepcopy(record)
                )
            )
    return SitePoseEvaluations(pharmacophores, keys, tuple(evaluations))
