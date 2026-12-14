"""Compare transfer of a probe response between two declared preparations."""

from dataclasses import dataclass, fields
from fractions import Fraction
from typing import Literal

from .conformational_design import EvidenceMatch, _match
from .functional_modulation import (
    FunctionalAssay,
    FunctionalChange,
    FunctionalModulation,
    FunctionalReadout,
    _text,
    assess_functional_modulation,
)
from .thermodynamic_coupling import ThermodynamicQuantity, _fixed_quantity

_Kind = Literal["additive", "positive", "fraction"]
_Metric = Literal["absolute", "fold"]
_Status = Literal[
    "within_tolerance",
    "outside_tolerance",
    "unresolved",
    "missing_conditions",
    "undefined_odds",
    "outside_domain",
]
_ONE = "dimensionless"


def _in_domain(kind, low, high):
    if kind == "fraction":
        return 0 <= low and high <= 1
    return kind == "additive" or low > 0


@dataclass(frozen=True)
class ProbeResponse:
    """One preparation observed without and with a probe at a fixed exposure.

    Both preparations share the assay design, including the intervention
    defining the comparison. Identify the preparation separately. Use a common
    normalization ID only for measurements on the same calibrated scale.
    Use None for a missing observation.
    """

    assay: FunctionalAssay
    preparation: str
    normalization_id: str
    kind: _Kind
    without_probe: FunctionalReadout | None
    with_probe: FunctionalReadout | None

    def __post_init__(self):
        if not isinstance(self.assay, FunctionalAssay):
            raise TypeError("a probe response requires a FunctionalAssay")
        _text(self.preparation, "preparation")
        _text(self.normalization_id, "normalization ID")
        if self.kind not in ("additive", "positive", "fraction"):
            raise ValueError("response kind must be additive, positive or fraction")
        if self.kind == "fraction" and self.assay.unit != _ONE:
            raise ValueError("a fraction requires the dimensionless unit")
        for name in ("without_probe", "with_probe"):
            q = getattr(self, name)
            if q is None:
                continue
            if not isinstance(q, FunctionalReadout):
                raise TypeError(f"{name} must be a FunctionalReadout")
            if q.unit != self.assay.unit:
                raise ValueError(f"{name} must use the declared assay unit")
            if not _in_domain(self.kind, *(q.bounds or (q.value, q.value))):
                raise ValueError(
                    f"{name} and its bounds must fit the {self.kind} domain"
                )

    def factor(self, *, inverse: bool = False) -> ThermodynamicQuantity | None:
        """Return the with/without ratio for a positive response or its odds.

        Request the reciprocal with inverse=True. Missing measurements,
        additive-only endpoints and fractions reaching 0 or 1 have no factor.
        """
        if not isinstance(inverse, bool):
            raise TypeError("inverse must be a boolean")
        before, after = self.without_probe, self.with_probe
        if self.kind == "additive" or before is None or after is None:
            return None
        if inverse:
            before, after = after, before
        x, y = _numbers(before), _numbers(after)
        if self.kind == "fraction":
            if not (_interior(before) and _interior(after)):
                return None
            x, y = tuple(map(_odds, x)), tuple(map(_odds, y))
        bounds = None
        if before.bounds and after.bounds:
            bounds = y[1] / x[2], y[2] / x[1]
        return _quantity(y[0] / x[0], _ONE, bounds)


@dataclass(frozen=True)
class ResponseScaleResult:
    """Effects on one scale, prediction in assay units and error in tolerance units."""

    source_effect: FunctionalChange | ThermodynamicQuantity | None
    target_effect: FunctionalChange | ThermodynamicQuantity | None
    prediction: ThermodynamicQuantity | None
    error: ThermodynamicQuantity | None
    status: _Status


@dataclass(frozen=True)
class ResponseScaleComparison:
    """Input pairs, context match, additive contrast and scale-specific results."""

    source: ProbeResponse
    target: ProbeResponse
    match: EvidenceMatch
    error_metric: _Metric
    tolerance: ThermodynamicQuantity
    contrast: FunctionalModulation | None
    results: dict[str, ResponseScaleResult]


def _context(pair):
    return {
        **{f.name: getattr(pair.assay, f.name) for f in fields(pair.assay)},
        "normalization_id": pair.normalization_id,
        "kind": pair.kind,
    }


def _numbers(q):
    # Evaluate arithmetic on the declared decimal values, including boundaries.
    return tuple(Fraction(str(x)) for x in (q.value, *(q.bounds or ())))


def _quantity(value, unit, bounds):
    try:
        result = ThermodynamicQuantity(value, unit, bounds)
    except OverflowError as exc:
        raise ValueError("response scale exceeds the finite numerical range") from exc
    for exact, stored in zip(
        (value, *(bounds or ())), (result.value, *(result.bounds or ())), strict=True
    ):
        if exact and not stored:
            raise ValueError("response scale underflow")
    return result


def _interior(q):
    low, high = q.bounds or (q.value, q.value)
    return 0 < low and high < 1


def _odds(p):
    return p / (1 - p)


def _transfer(scale, a, b, c):
    if scale == "additive":
        return c + b - a
    if scale == "multiplicative":
        return c * b / a
    odds = _odds(c) * _odds(b) / _odds(a)
    return odds / (1 + odds)


def _predict(scale, a, b, c):
    if scale == "baseline":
        return _numbers(c) if c is not None else None
    if a is None or b is None or c is None:
        return None
    if scale == "odds" and not all(map(_interior, (a, b, c))):
        return None
    x, y, z = map(_numbers, (a, b, c))
    point = _transfer(scale, x[0], y[0], z[0])
    if a.bounds and b.bounds and c.bounds:
        # Each rule decreases in A and increases in B and C.
        return (
            point,
            _transfer(scale, x[2], y[1], z[1]),
            _transfer(scale, x[1], y[2], z[2]),
        )
    return (point,)


def _agreement(p, observation, metric, tolerance):
    d = _numbers(observation)
    absolute = metric == "absolute"
    point = abs(p[0] - d[0]) if absolute else max(p[0] / d[0], d[0] / p[0])
    bounds = None
    if len(p) == 3 and observation.bounds:
        _, lo, hi = p
        _, left, right = d
        # Equality inside overlapping ranges can minimize error away from corners.
        if absolute:
            bounds = max(0, lo - right, left - hi), max(hi - left, right - lo)
        else:
            bounds = max(1, lo / right, left / hi), max(hi / left, right / lo)
    # Compare at the precision of the reported bounds.
    error = _quantity(point, tolerance.unit, bounds)
    status = "unresolved"
    if error.bounds is not None:
        if error.bounds[1] <= tolerance.value:
            status = "within_tolerance"
        elif error.bounds[0] > tolerance.value:
            status = "outside_tolerance"
    return error, status


def compare_response_scales(
    source: ProbeResponse,
    target: ProbeResponse,
    *,
    tolerance: ThermodynamicQuantity,
    error_metric: _Metric = "absolute",
) -> ResponseScaleComparison:
    """Test transfer of a probe effect between two matched preparations.

    For source A, B and target C, D (without, with probe), compare D with
    C and C+B-A. Positive responses also test C*B/A. Fractions also test
    transfer of the source odds ratio to C. Only the preparation may vary
    outside the shared assay context. A context mismatch returns no results.

    Use an absolute tolerance in the assay unit, or a dimensionless fold
    tolerance >= 1 for positive responses. A prediction agrees only when its
    entire error interval meets the inclusive limit. Missing bounds leave
    agreement unresolved. Bounds describe a joint enclosing rectangle.
    Missing D leaves forecasts intact. Predictions are never clipped.
    """
    if not isinstance(source, ProbeResponse) or not isinstance(target, ProbeResponse):
        raise TypeError("source and target must be ProbeResponse records")
    if error_metric not in ("absolute", "fold"):
        raise ValueError("error metric must be absolute or fold")
    if error_metric == "fold" and source.kind != "positive":
        raise ValueError("fold error requires a positive response")
    unit = _ONE if error_metric == "fold" else source.assay.unit
    limit = _fixed_quantity(tolerance, unit, "tolerance")
    if limit < (1 if error_metric == "fold" else 0):
        raise ValueError(
            "absolute tolerance must be nonnegative and fold tolerance at least one"
        )

    a, b = source.without_probe, source.with_probe
    c, d = target.without_probe, target.with_probe
    missing = tuple(
        f"{role}.{arm}"
        for role, pair in (("source", source), ("target", target))
        for arm in ("without_probe", "with_probe")
        if getattr(pair, arm) is None
    )
    match = _match(_context(source), _context(target), missing)
    if match.status == "incompatible":
        return ResponseScaleComparison(
            source, target, match, error_metric, tolerance, None, {}
        )

    contrast = assess_functional_modulation(
        source.assay,
        basal=a,
        probe_only=b,
        intervention_only=c,
        combined=d,
        neutral_margin=0,
    )
    effects = {
        "baseline": (None, None),
        "additive": (contrast.probe_effect, contrast.probe_effect_with_intervention),
    }
    if source.kind != "additive":
        relative = "odds" if source.kind == "fraction" else "multiplicative"
        effects[relative] = source.factor(), target.factor()

    results = {}
    for scale, (first, second) in effects.items():
        # Preserve repeating predictions (e.g. 1/3) through error computation.
        values = _predict(scale, a, b, c)
        prediction = None
        error = None
        if values is None:
            status = "missing_conditions" if None in (a, b, c) else "undefined_odds"
        else:
            prediction = _quantity(values[0], c.unit, values[1:] or None)
            if not _in_domain(source.kind, min(values), max(values)):
                status = "outside_domain"
            elif d is None:
                status = "missing_conditions"
            else:
                error, status = _agreement(values, d, error_metric, tolerance)
        results[scale] = ResponseScaleResult(first, second, prediction, error, status)
    return ResponseScaleComparison(
        source, target, match, error_metric, tolerance, contrast, results
    )
