"""Separate pooled site association from declared sequence-group structure."""

from dataclasses import dataclass
from itertools import product
from math import fsum

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import INFORMATION, SEQUENCE_WEIGHTING
from .functional_modulation import _text
from .functional_mutation import ResidueIdentity, _position
from .site_coevolution import ProteinAlignment, _bits, _positions, _weights


@dataclass(frozen=True)
class LineageCovariationPair:
    """Raw and conditional MI with within-group support, in original residue IDs."""

    site: ResidueIdentity
    functional: ResidueIdentity
    status: str
    pooled_bits: float | None
    conditional_bits: float | None
    lineage_bits: tuple[tuple[str, float], ...]
    varying_lineages: tuple[str, ...]


@dataclass(frozen=True)
class LineageCovariation(CitedResult):
    """Descriptive conditional association; not a phylogenetic evolutionary model."""

    alignment: ProteinAlignment
    lineages: tuple[str, ...]
    provenance: str
    reweight: bool
    weights: tuple[float, ...] | None
    lineage_support: tuple[tuple[str, int, float], ...]
    minimum_rows: int
    pairs: tuple[LineageCovariationPair, ...]


def assess_lineage_covariation(
    alignment,
    *,
    site,
    functional,
    lineages,
    provenance,
    reweight=True,
    minimum_rows=2,
) -> LineageCovariation:
    """Compare I(site;receiver) and I(site;receiver | supplied lineage).

    Require one explicit lineage label per alignment row. Use the same globally
    defined weights in pooled and conditional tables; group masses sum to the
    pooled mass. Reweighting uses the existing >80% identity neighborhoods on
    all complete columns. Do not drop gaps pairwise or infer lineage labels.

    A group smaller than minimum_rows withholds the conditional score. Constant
    within-group variables give zero MI and remain visible in varying_lineages.
    Conditioning on coarse groups is a diagnostic, not full phylogenetic
    correction, direct coupling, causal evidence or a small-sample bias fix.
    """
    if not isinstance(alignment, ProteinAlignment):
        raise TypeError("supply a ProteinAlignment")
    if type(reweight) is not bool:
        raise TypeError("reweight must be boolean")
    if type(minimum_rows) is not int or minimum_rows < 2:
        raise ValueError("minimum_rows must be an integer of at least two")
    _text(provenance, "lineage provenance")
    labels = _sequence(lineages, "lineage labels")
    if len(labels) != len(alignment.sequences):
        raise ValueError("supply one lineage label per sequence")
    for label in labels:
        _text(label, "lineage label")
    sites = _positions(_sequence(site, "site residues"))
    targets = _positions(_sequence(functional, "functional residues"))
    if not sites or not targets or sites.keys() & targets.keys():
        raise ValueError("supply two nonempty disjoint residue selections")
    requested = sites | targets
    lookup = {}
    for i, residue in enumerate(alignment.residues):
        if residue is not None:
            if requested.get(_position(residue), residue) != residue:
                raise ValueError("selection conflicts with reference residue name")
            lookup[residue] = i
    axis = tuple(zip(*alignment.sequences, strict=True))
    complete = tuple(i for i, col in enumerate(axis) if "-" not in col)
    weights = (
        (_weights(alignment.sequences, complete) if reweight else (1,) * len(labels))
        if complete
        else None
    )
    groups = {
        label: tuple(i for i, other in enumerate(labels) if other == label)
        for label in sorted(set(labels))
    }
    support = tuple(
        (
            key,
            len(indices),
            0.0 if weights is None else float(sum(weights[i] for i in indices)),
        )
        for key, indices in groups.items()
    )
    small = any(len(indices) < minimum_rows for indices in groups.values())
    pairs = []
    calculated = False
    for a, b in product(sites.values(), targets.values()):
        i, j = lookup.get(a), lookup.get(b)
        status, pooled, conditional, group_bits, varying = (
            "unmapped",
            None,
            None,
            [],
            [],
        )
        if i is not None and j is not None:
            status = "gapped"
            if i in complete and j in complete:
                calculated = True
                pooled = _bits(axis[i], axis[j], weights)
                status = "insufficient_lineage_rows" if small else "conditioned"
                if not small:
                    total = sum(weights)
                    terms = []
                    for key, indices in groups.items():
                        left = tuple(axis[i][k] for k in indices)
                        right = tuple(axis[j][k] for k in indices)
                        local_weights = tuple(weights[k] for k in indices)
                        bits = _bits(left, right, local_weights)
                        group_bits.append((key, bits))
                        terms.append(float(sum(local_weights) / total) * bits)
                        if len(set(left)) > 1 and len(set(right)) > 1:
                            varying.append(key)
                    conditional = fsum(terms)
        pairs.append(
            LineageCovariationPair(
                a, b, status, pooled, conditional, tuple(group_bits), tuple(varying)
            )
        )
    criteria = (
        [(INFORMATION, "pooled and lineage-conditional mutual information")]
        if calculated
        else []
    )
    if complete and reweight:
        criteria.append(
            (SEQUENCE_WEIGHTING, "global inverse sequence neighborhood counts")
        )
    return LineageCovariation(
        alignment,
        labels,
        provenance,
        reweight,
        None if weights is None else tuple(map(float, weights)),
        support,
        minimum_rows,
        tuple(pairs),
        attribution=record("assess_lineage_covariation", *criteria),
    )
