"""Resolve a three-site interaction from distinguishable equilibrium occupancies."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import log, prod

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import LINKAGE, OCCUPANCY_FACTORS
from .ensemble_linkage import _positive_ratio
from .functional_modulation import _finite, _text
from .thermodynamic_coupling import (
    _ENERGY_UNIT,
    _GAS_CONSTANT,
    BindingCycleContext,
    ThermodynamicQuantity,
)

_Sites = tuple[str, str, str]
_Pattern = tuple[str, ...]
_Weights = tuple[tuple[_Pattern, float], ...]


@dataclass(frozen=True)
class PairwiseTriplePrediction(CitedResult):
    """Seven supplied statistical weights and the predicted eighth on their scale."""

    context: BindingCycleContext
    sites: _Sites
    weights: _Weights
    provenance: str
    predicted_weight: float


@dataclass(frozen=True)
class ConditionalPairLinkage:
    """Pair association ratios with the third site fixed vacant or occupied."""

    pair: tuple[str, str]
    third_site: str
    when_vacant: float
    when_occupied: float


@dataclass(frozen=True)
class ThreeSiteLinkage(CitedResult):
    """Three conditional cycles and the shared departure from a pairwise model.

    The dimensionless three_site_factor equals the observed triple weight
    divided by pairwise_weight. The change in pair coupling free energy
    upon third-site occupancy is in kJ/mol. All estimates are points.
    """

    context: BindingCycleContext
    sites: _Sites
    weights: _Weights
    provenance: str
    pairwise_weight: float
    pairs: tuple[ConditionalPairLinkage, ...]
    three_site_factor: float
    coupling_change: ThermodynamicQuantity


def _table(context, sites, weights, provenance, *, prediction):
    if not isinstance(context, BindingCycleContext):
        raise TypeError("supply a BindingCycleContext")
    _text(provenance, "weight provenance")
    sites = _sequence(sites, "site labels")
    for site in sites:
        _text(site, "site label")
    if len(sites) != 3 or len(set(sites)) != 3:
        raise ValueError("supply three distinct sites")
    if not isinstance(weights, Mapping):
        raise TypeError("supply a mapping of occupancy tuples to weights")

    values = {}
    for occupied, weight in weights.items():
        if not isinstance(occupied, tuple):
            raise TypeError("each occupancy key must be a tuple of site labels")
        key = frozenset(occupied)
        if not key.issubset(sites) or len(key) != len(occupied):
            raise ValueError(
                "each occupied site must appear once and belong to the model"
            )
        if key in values:
            raise ValueError("duplicate occupancy pattern")
        if prediction and len(key) == 3:
            raise ValueError("withhold the triple weight for a pairwise prediction")
        value = _finite(weight, "occupancy weight")
        if value <= 0:
            raise ValueError("occupancy weights must be strictly positive")
        values[key] = Fraction(value)

    size = 7 if prediction else 8
    if len(values) != size:
        raise ValueError(f"require all {size} distinct occupancy patterns")

    def weight(*occupied):
        return values[frozenset(occupied)]

    records = tuple(
        (key, float(weight(*key)))
        for n in range(3 if prediction else 4)
        for key in combinations(sites, n)
    )
    return sites, records, weight


def _pairwise_weight(sites, w):
    # Exact products avoid overflow and preserve arbitrary common normalizations.
    doubles = prod(w(*pair) for pair in combinations(sites, 2))
    singles = prod(w(site) for site in sites)
    return w() * doubles / singles


def predict_pairwise_triple_weight(
    context: BindingCycleContext,
    *,
    sites: Sequence[str],
    weights: Mapping[_Pattern, float],
    provenance: str,
) -> PairwiseTriplePrediction:
    """Predict triple occupancy weight assuming only single and pair terms.

    Use three distinguishable binary sites in one equilibrium preparation.
    Supply the empty tuple, all singletons and all pairs as keys, in any
    order. Withhold the triple. Use strictly positive, dimensionless
    statistical weights on one scale. The result has that same scale.
    For a blind comparison use weights relative to the vacant pattern so
    their normalization does not require observing the held-out state.
    """
    sites, records, w = _table(context, sites, weights, provenance, prediction=True)
    predicted = _positive_ratio(_pairwise_weight(sites, w), 1, name="predicted weight")
    return PairwiseTriplePrediction(
        context,
        sites,
        records,
        provenance,
        predicted,
        attribution=record(
            "predict_pairwise_triple_weight",
            (
                OCCUPANCY_FACTORS,
                "factorization of microstate weights with unit three-site interaction",
            ),
        ),
    )


def assess_three_site_linkage(
    context: BindingCycleContext,
    *,
    sites: Sequence[str],
    weights: Mapping[_Pattern, float],
    provenance: str,
) -> ThreeSiteLinkage:
    """Compare each pair's linkage with the remaining site vacant and occupied.

    Supply all eight positive equilibrium weights using the convention of
    predict_pairwise_triple_weight. For A and B, the vacant ratio is
    w(AB) w(empty) / (w(A) w(B)). At occupied C it becomes
    w(ABC) w(C) / (w(AC) w(BC)). Their quotient is the same for all
    choices of the third site. A factor above one moves pair linkage
    toward more favorable association, even if it remains unfavorable.
    This is an effective equilibrium interaction, with no pathway inference.
    """
    sites, records, w = _table(context, sites, weights, provenance, prediction=False)
    triple = w(*sites)
    predicted = _pairwise_weight(sites, w)
    predicted_value = _positive_ratio(predicted, 1, name="predicted weight")
    factor = _positive_ratio(triple, predicted, name="three-site factor")
    change = ThermodynamicQuantity(
        -_GAS_CONSTANT * context.temperature.value * log(factor), _ENERGY_UNIT
    )
    pairs = []
    for a, b in combinations(sites, 2):
        (c,) = set(sites) - {a, b}
        vacant = _positive_ratio(w(a, b) * w(), w(a) * w(b))
        occupied = _positive_ratio(triple * w(c), w(a, c) * w(b, c))
        pairs.append(ConditionalPairLinkage((a, b), c, vacant, occupied))
    return ThreeSiteLinkage(
        context,
        sites,
        records,
        provenance,
        predicted_value,
        tuple(pairs),
        factor,
        change,
        attribution=record(
            "assess_three_site_linkage",
            (
                OCCUPANCY_FACTORS,
                "three-site interaction from the eight occupancy weights",
            ),
            (LINKAGE, "four-state association ratios at fixed third-site occupancy"),
        ),
    )
