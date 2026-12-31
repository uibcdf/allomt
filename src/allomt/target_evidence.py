"""Assemble curated allostery claims without interpreting retrieval silence."""

from collections import defaultdict
from dataclasses import dataclass

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from .functional_modulation import _finite, _text


@dataclass(frozen=True)
class AllosteryEvidenceContext:
    """Exact curator-declared comparison; None denotes an unknown field.

    Conditions include both reference and treated preparations/exposures.
    Equal strings declare compatibility; this operation neither resolves
    synonyms nor establishes experimental comparability independently.
    """

    target: str
    construct: str | None
    site: str | None
    modulator: str | None
    assay: str | None
    conditions: str | None
    endpoint: str | None
    unit: str | None

    def __post_init__(self):
        _text(self.target, "target identifier")
        for name in self.__dataclass_fields__:
            value = getattr(self, name)
            if value is not None:
                _text(value, name)

    @property
    def complete(self):
        return all(
            getattr(self, name) is not None for name in self.__dataclass_fields__
        )


@dataclass(frozen=True)
class AllosteryObservation:
    """A curated observation, prediction or explicitly synthetic control.

    Direction is supplied by the curator relative to the declared comparison,
    not inferred from a raw interval. The interval retains the context's unit.
    """

    observation_id: str
    context: AllosteryEvidenceContext
    direction: str
    source_id: str
    location: str
    basis: str = "experimental"
    interval: tuple[float, float] | None = None

    def __post_init__(self):
        for name in ("observation_id", "source_id", "location"):
            _text(getattr(self, name), name)
        if not isinstance(self.context, AllosteryEvidenceContext):
            raise TypeError("supply an AllosteryEvidenceContext")
        if self.direction not in ("increased", "decreased", "unchanged", "uncertain"):
            raise ValueError(
                "direction must be increased, decreased, unchanged or uncertain"
            )
        if self.basis not in ("experimental", "prediction", "control"):
            raise ValueError("basis must be experimental, prediction or control")
        if self.interval is not None:
            values = _sequence(self.interval, "interval bounds")
            if len(values) != 2 or self.context.unit is None:
                raise ValueError("an interval needs two bounds and an explicit unit")
            lower, upper = (_finite(value, "interval bound") for value in values)
            if lower > upper:
                raise ValueError("interval bounds must be ordered")
            object.__setattr__(self, "interval", (lower, upper))


@dataclass(frozen=True)
class EvidenceSourceReceipt:
    """A source identity check performed by the acquisition provider/caller.

    Exact source resolution does not verify the biochemical assertion. Keep
    the original acquisition trace separately; a bibliography is optional.
    """

    source_id: str
    status: str
    resolved_id: str | None = None

    def __post_init__(self):
        _text(self.source_id, "requested source ID")
        if self.status not in (
            "retrieved",
            "source_returned_no_record",
            "retrieval_failed",
            "unresolved_identity",
        ):
            raise ValueError("unknown acquisition status")
        if self.resolved_id is not None:
            _text(self.resolved_id, "resolved source ID")

    @property
    def verified(self):
        return self.status == "retrieved" and self.resolved_id == self.source_id


@dataclass(frozen=True)
class EvidenceAgreement:
    """Directions for one complete context and one evidence basis."""

    context: AllosteryEvidenceContext
    basis: str
    observation_ids: tuple[str, ...]
    opposing_directions: bool


@dataclass(frozen=True)
class TargetAllosteryEvidence(CitedResult):
    """Curated evidence with source coverage and incomparable claims preserved."""

    target: str
    status: str
    observations: tuple[AllosteryObservation, ...]
    sources: tuple[EvidenceSourceReceipt, ...]
    verified_observation_ids: tuple[str, ...]
    unverified_observation_ids: tuple[str, ...]
    control_observation_ids: tuple[str, ...]
    incomplete_context_ids: tuple[str, ...]
    comparisons: tuple[EvidenceAgreement, ...]


def assemble_target_evidence(
    target: str,
    *,
    observations,
    sources,
    bibliography=(),
) -> TargetAllosteryEvidence:
    """Group exact-context curated claims from caller-verified source identities.

    Acquisition belongs to Sabueso. This dependency-free operation accepts
    its interpreted receipts or saved equivalents and never performs a search.
    Publication counts are not observations. Unknown contexts never establish
    a conflict, and predictions and controls stay separate from experiments.
    Supply original bibliographic dictionaries keyed by their source IDs to
    credit only sources of verified, nonsynthetic assertions.
    """
    _text(target, "target identifier")
    observations = _sequence(observations, "curated observations")
    sources = _sequence(sources, "source receipts")
    for values, cls, field in (
        (observations, AllosteryObservation, "observation_id"),
        (sources, EvidenceSourceReceipt, "source_id"),
    ):
        if any(not isinstance(value, cls) for value in values):
            raise TypeError(f"supply {cls.__name__} records")
        if len({getattr(value, field) for value in values}) != len(values):
            raise ValueError(f"duplicate {field}")
    if any(row.context.target != target for row in observations):
        raise ValueError("every observation must match the requested target")
    source_by_id = {source.source_id: source for source in sources}
    verified, unverified, controls, incomplete = [], [], [], []
    groups = defaultdict(list)
    credited = set()
    for row in observations:
        source = source_by_id.get(row.source_id)
        if row.basis != "control" and (source is None or not source.verified):
            unverified.append(row.observation_id)
            continue
        if row.basis == "control":
            controls.append(row.observation_id)
        else:
            verified.append(row.observation_id)
            credited.add(row.source_id)
        if not row.context.complete:
            incomplete.append(row.observation_id)
            continue
        groups[row.context, row.basis].append(row)
    comparisons = tuple(
        EvidenceAgreement(
            context,
            basis,
            tuple(row.observation_id for row in rows),
            {"increased", "decreased"} <= {row.direction for row in rows},
        )
        for (context, basis), rows in groups.items()
    )
    references = {}
    for source in bibliography:
        if not isinstance(source, dict) or not isinstance(source.get("id"), str):
            raise ValueError("bibliography entries need a source id")
        if source["id"] in references:
            raise ValueError("duplicate bibliography source ID")
        references[source["id"]] = source
    status = (
        "no_curated_observations"
        if not observations
        else "controls_only"
        if len(controls) == len(observations)
        else "incomplete"
        if unverified or incomplete
        else "curated_evidence"
    )
    return TargetAllosteryEvidence(
        target,
        status,
        observations,
        sources,
        tuple(verified),
        tuple(unverified),
        tuple(controls),
        tuple(incomplete),
        comparisons,
        attribution=record(
            "assemble_target_evidence",
            sources=tuple(
                references[key] for key in sorted(credited & references.keys())
            ),
        ),
    )
