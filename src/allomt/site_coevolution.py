"""Compare candidate and functional regions in a supplied family alignment."""

from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import fsum
from typing import Literal

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import AVERAGE_PRODUCT, INFORMATION, SEQUENCE_WEIGHTING
from .functional_modulation import _text
from .functional_mutation import ResidueIdentity, _position
from .reporter_dependence import _information

_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")


def _positions(residues):
    result = {}
    for residue in residues:
        if (
            not isinstance(residue, ResidueIdentity)
            or residue.residue_name not in _AMINO_ACIDS
        ):
            raise ValueError(
                "supply ResidueIdentity entries with one-letter amino acid names"
            )
        key = _position(residue)
        if key in result:
            raise ValueError("each chain and residue ID must be unique")
        result[key] = residue
    return result


@dataclass(frozen=True)
class ProteinAlignment:
    """Aligned protein rows and one reference residue or None per column.

    Use canonical uppercase one-letter amino acids and '-' for gaps. The
    reference participates in the counts. A reference gap cannot be mapped.
    """

    reference_id: str
    sequence_ids: tuple[str, ...]
    sequences: tuple[str, ...]
    residues: tuple[ResidueIdentity | None, ...]
    provenance: str

    def __post_init__(self):
        _text(self.reference_id, "reference ID")
        _text(self.provenance, "alignment provenance")
        ids = _sequence(self.sequence_ids, "sequence IDs")
        rows = _sequence(self.sequences, "aligned sequences")
        residues = _sequence(self.residues, "reference residues")
        for name in ids:
            _text(name, "sequence ID")
        if len(ids) != len(rows) or len(rows) < 2 or len(set(ids)) != len(ids):
            raise ValueError(
                "supply at least two aligned rows with distinct sequence IDs"
            )
        if self.reference_id not in ids:
            raise ValueError("reference ID must identify an aligned sequence")
        for row in rows:
            if not isinstance(row, str) or not row or len(row) != len(residues):
                raise ValueError(
                    "each sequence must span the same nonempty column axis"
                )
            if set(row) - _AMINO_ACIDS - {"-"} or not set(row) & _AMINO_ACIDS:
                raise ValueError(
                    "use canonical amino acids and '-' with at least one residue per row"
                )
        reference = rows[ids.index(self.reference_id)]
        _positions(r for r in residues if r is not None)
        for letter, residue in zip(reference, residues, strict=True):
            if residue is not None and letter != residue.residue_name:
                raise ValueError("residue mapping disagrees with the aligned reference")
        object.__setattr__(self, "sequence_ids", ids)
        object.__setattr__(self, "sequences", rows)
        object.__setattr__(self, "residues", residues)


@dataclass(frozen=True)
class AlignmentColumn:
    """Support and background at an original zero-based alignment column."""

    index: int
    residue: ResidueIdentity | None
    non_gap_rows: int
    entropy_bits: float | None
    mean_information_bits: float | None


@dataclass(frozen=True)
class ResidueCovariation:
    """A requested site–function comparison, including unsupported pairs."""

    site: ResidueIdentity
    functional: ResidueIdentity
    site_column: int | None
    functional_column: int | None
    status: Literal[
        "unmapped",
        "gapped",
        "conserved",
        "insufficient_columns",
        "zero_background",
        "scored",
    ]
    information_bits: float | None = None
    background_bits: float | None = None

    @property
    def corrected_bits(self) -> float | None:
        """Signed excess over the average product background."""
        if self.background_bits is None:
            return None
        return self.information_bits - self.background_bits


@dataclass(frozen=True)
class SiteCoevolution(CitedResult):
    """Sequence association evidence on two prespecified sets of residues."""

    alignment: ProteinAlignment
    reweight: bool
    weights: tuple[float, ...] | None
    columns: tuple[AlignmentColumn, ...]
    mean_information_bits: float | None
    pairs: tuple[ResidueCovariation, ...]

    @property
    def effective_sequences(self) -> float | None:
        """Sum of row weights, without an independence assumption."""
        return None if self.weights is None else fsum(self.weights)


def _weights(rows, complete):
    neighbors = [1] * len(rows)
    for i, j in combinations(range(len(rows)), 2):
        matches = sum(rows[i][k] == rows[j][k] for k in complete)
        if 5 * matches > 4 * len(complete):
            neighbors[i] += 1
            neighbors[j] += 1
    # Exact masses keep independent tables at zero even for thirds.
    return tuple(Fraction(1, k) if k > 1 else 1 for k in neighbors)


def _bits(left, right, weights):
    table = Counter()
    for x, y, w in zip(left, right, weights, strict=True):
        table[x, y] += w
    return _information(table)


def _compare(a, b, lookup, columns, information, overall, n_complete):
    i, j = lookup.get(a), lookup.get(b)
    pair = a, b, i, j
    if i is None or j is None:
        return ResidueCovariation(*pair, "unmapped")
    left, right = columns[i], columns[j]
    if left.entropy_bits is None or right.entropy_bits is None:
        return ResidueCovariation(*pair, "gapped")
    bits = information[min(i, j), max(i, j)]
    if left.entropy_bits == 0 or right.entropy_bits == 0:
        return ResidueCovariation(*pair, "conserved", bits)
    if n_complete < 3:
        return ResidueCovariation(*pair, "insufficient_columns", bits)
    if overall == 0:
        return ResidueCovariation(*pair, "zero_background", bits)
    background = left.mean_information_bits * right.mean_information_bits / overall
    return ResidueCovariation(*pair, "scored", bits, background)


def assess_site_coevolution(
    alignment: ProteinAlignment,
    *,
    site: Iterable[ResidueIdentity],
    functional: Iterable[ResidueIdentity],
    reweight: bool = True,
) -> SiteCoevolution:
    """Measure covariation between candidate and functional residues in bits.

    Use all ungapped columns for the background, including conserved and
    unmapped columns. By default each sequence receives the reciprocal
    count of rows exceeding 80% identity to it on that same axis, including
    itself. Disable reweighting for unit masses. No pseudocounts are added.

    The average product correction requires at least three complete columns
    and a positive global mean. The signed residual is descriptive. Common
    ancestry, indirect effects and spatial contacts can all contribute.
    """
    if not isinstance(alignment, ProteinAlignment):
        raise TypeError("supply a ProteinAlignment")
    if not isinstance(reweight, bool):
        raise TypeError("reweight must be boolean")
    region = _positions(_sequence(site, "site residues"))
    receivers = _positions(_sequence(functional, "functional residues"))
    if not region or not receivers or region.keys() & receivers.keys():
        raise ValueError("supply two nonempty disjoint residue selections")
    requested = region | receivers
    lookup = {}
    for i, residue in enumerate(alignment.residues):
        if residue is not None:
            if requested.get(_position(residue), residue) != residue:
                raise ValueError("selection conflicts with the reference residue name")
            lookup[residue] = i

    rows = alignment.sequences
    axis = tuple(zip(*rows, strict=True))
    complete = tuple(i for i, col in enumerate(axis) if "-" not in col)
    weights = None
    criteria = []
    if complete:
        weights = (1,) * len(rows)
        if reweight:
            weights = _weights(rows, complete)
            criteria.append(
                (
                    SEQUENCE_WEIGHTING,
                    "inverse sequence neighborhood count above 80% identity",
                )
            )
        criteria.append((INFORMATION, "column entropy and mutual information in bits"))
    entropy = {i: _bits(axis[i], axis[i], weights) for i in complete}
    # Keep only requested cells. Every off-diagonal pair still contributes
    # to the two column means, independently of the selected regions.
    sources = {lookup[r] for r in region.values() if r in lookup}
    targets = {lookup[r] for r in receivers.values() if r in lookup}
    information = {}
    totals = Counter()
    for i, j in combinations(complete, 2):
        bits = _bits(axis[i], axis[j], weights)
        totals[i] += bits
        totals[j] += bits
        if (i in sources and j in targets) or (j in sources and i in targets):
            information[i, j] = bits
    means = {i: total / (len(complete) - 1) for i, total in totals.items()}
    overall = fsum(means.values()) / len(means) if means else None
    columns = tuple(
        AlignmentColumn(
            i,
            alignment.residues[i],
            len(rows) - col.count("-"),
            entropy.get(i),
            means.get(i),
        )
        for i, col in enumerate(axis)
    )
    pairs = tuple(
        _compare(a, b, lookup, columns, information, overall, len(complete))
        for a, b in product(region.values(), receivers.values())
    )
    if any(pair.background_bits is not None for pair in pairs):
        criteria.append(
            (AVERAGE_PRODUCT, "average product correction of mutual information")
        )
    return SiteCoevolution(
        alignment,
        reweight,
        tuple(map(float, weights)) if weights is not None else None,
        columns,
        overall,
        pairs,
        attribution=record("assess_site_coevolution", *criteria),
    )
