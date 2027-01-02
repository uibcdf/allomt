"""Interpret measured elementary binding rates under allosteric interventions."""

from dataclasses import dataclass
from math import exp, isfinite, log

from ._ackredit import CitedResult, record
from ._references import EPISTASIS, RELAXATION
from .functional_modulation import _direction, _finite, _neutral_margin, _text
from .thermodynamic_coupling import (
    BindingCycleContext,
    ThermodynamicQuantity,
    _fixed_quantity,
    _kd_energy,
)
from .two_state_exchange import _fraction

_BINDING_RATES = {
    "id": "doi:10.1385/1-59259-912-5:323",
    "type": "article",
    "title": "Ligand binding with stopped-flow rapid mixing",
    "authors": ["Hargrove, Mark S."],
    "journal": "Methods in Molecular Biology",
    "year": 2005,
    "volume": "305",
    "pages": "323--341",
    "doi": "10.1385/1-59259-912-5:323",
}
_ON_UNIT = "L/(mol*s)"
_OFF_UNIT = "1/s"
_KD_UNIT = "mol/L"


def _require_positive_quantity(quantity, unit):
    if not isinstance(quantity, ThermodynamicQuantity) or quantity.unit != unit:
        raise ValueError(f"supply a ThermodynamicQuantity in {unit}")
    if (quantity.bounds or (quantity.value,))[0] <= 0:
        raise ValueError(f"estimate and bounds in {unit} must be strictly positive")


@dataclass(frozen=True)
class BindingRateObservation:
    """On/off rates for an explicitly declared elementary binding step."""

    context: BindingCycleContext
    ligand: str
    condition: str
    association: ThermodynamicQuantity | None
    dissociation: ThermodynamicQuantity | None
    provenance: str

    def __post_init__(self):
        if not isinstance(self.context, BindingCycleContext):
            raise TypeError("supply a BindingCycleContext")
        for name in ("ligand", "condition", "provenance"):
            _text(getattr(self, name), name)
        if self.association is not None:
            _require_positive_quantity(self.association, _ON_UNIT)
        if self.dissociation is not None:
            _require_positive_quantity(self.dissociation, _OFF_UNIT)


@dataclass(frozen=True)
class EquilibriumBindingObservation:
    """Kd and explicit dependence on the kinetics, for one matching condition."""

    context: BindingCycleContext
    ligand: str
    condition: str
    kd: ThermodynamicQuantity
    basis: str
    provenance: str

    def __post_init__(self):
        if not isinstance(self.context, BindingCycleContext):
            raise TypeError("supply a BindingCycleContext")
        for name in ("ligand", "condition", "provenance"):
            _text(getattr(self, name), name)
        _require_positive_quantity(self.kd, _KD_UNIT)
        if self.basis not in ("independent", "rate_derived", "unknown"):
            raise ValueError(
                "supply independent, rate_derived or unknown equilibrium basis"
            )


@dataclass(frozen=True)
class BindingRateAssessment(CitedResult):
    """Rate-derived quantities and explicit status of the equilibrium comparator."""

    rates: BindingRateObservation
    equilibrium: EquilibriumBindingObservation | None
    kinetic_kd: ThermodynamicQuantity | None
    residence_time: ThermodynamicQuantity | None
    dissociation_half_time: ThermodynamicQuantity | None
    equilibrium_log_residual: ThermodynamicQuantity | None
    equilibrium_status: str
    point_within_tolerance: bool | None
    log_tolerance: float


@dataclass(frozen=True)
class BindingRateContrast(CitedResult):
    """Log-ratio contrast of rate or affinity terms on the supplied arm order."""

    arms: tuple[BindingRateObservation, ...]
    association_log_ratio: ThermodynamicQuantity | None
    dissociation_log_ratio: ThermodynamicQuantity | None
    kd_log_ratio: ThermodynamicQuantity | None
    directions: tuple[str, str, str]
    log_margin: float


@dataclass(frozen=True)
class BindingFractionPrediction(CitedResult):
    """Point and optional input-bound prediction for one fixed free-ligand exposure."""

    rates: BindingRateObservation
    free_ligand: ThermodynamicQuantity
    initial_fraction: float
    delay: ThermodynamicQuantity
    fraction: ThermodynamicQuantity | None


def _ratio(numerator, denominator, unit):
    value = numerator.value / denominator.value
    bounds = None
    if numerator.bounds is not None and denominator.bounds is not None:
        bounds = (
            numerator.bounds[0] / denominator.bounds[1],
            numerator.bounds[1] / denominator.bounds[0],
        )
    if any(not isfinite(x) or x <= 0 for x in (value, *(bounds or ()))):
        raise ValueError("ratio outside the positive finite floating-point range")
    return ThermodynamicQuantity(value, unit, bounds)


def _log_ratio(numerators, denominators):
    if any(x is None for x in (*numerators, *denominators)):
        return None
    # Unit thermal energy evaluates the same dimensionless log-ratio kernel.
    result = _kd_energy(1.0, numerators, denominators)
    return ThermodynamicQuantity(result.value, "dimensionless", result.bounds)


def assess_binding_rates(
    rates: BindingRateObservation,
    *,
    equilibrium: EquilibriumBindingObservation | None = None,
    log_tolerance: float = 0.0,
) -> BindingRateAssessment:
    """Derive Kd, mean lifetime and washout half-time for one elementary step.

    Equilibrium checks compare the supplied matched Kd to the calculated one.
    The caller declares whether it derives from the same rates. Point
    tolerance is independent of the conservative parameter bounds.
    A missing on-rate still permits single-exponential exit quantities.
    """
    if not isinstance(rates, BindingRateObservation):
        raise TypeError("supply BindingRateObservation")
    if equilibrium is not None:
        if not isinstance(equilibrium, EquilibriumBindingObservation):
            raise TypeError("supply EquilibriumBindingObservation")
        if any(
            getattr(rates, name) != getattr(equilibrium, name)
            for name in ("context", "ligand", "condition")
        ):
            raise ValueError("equilibrium comparator must use the exact rate context")
    tolerance = _neutral_margin(log_tolerance)
    off, on = rates.dissociation, rates.association
    kd = None if on is None or off is None else _ratio(off, on, _KD_UNIT)
    residence = half_time = None
    if off is not None:
        residence = _ratio(ThermodynamicQuantity(1, "dimensionless", (1, 1)), off, "s")
        half = log(2)
        half_time = _ratio(
            ThermodynamicQuantity(half, "dimensionless", (half, half)), off, "s"
        )
    residual = None
    within = None
    if equilibrium is None:
        status = "no_equilibrium_observation"
    elif kd is None:
        status = "missing_rates"
    else:
        residual = _log_ratio((off,), (on, equilibrium.kd))
        within = abs(residual.value) <= tolerance
        status = equilibrium.basis
    criteria = (
        ()
        if off is None
        else (
            (
                _BINDING_RATES,
                "elementary dissociation and available rate-derived affinity",
            ),
        )
    )
    return BindingRateAssessment(
        rates,
        equilibrium,
        kd,
        residence,
        half_time,
        residual,
        status,
        within,
        tolerance,
        attribution=record("assess_binding_rates", *criteria),
    )


def _contrast(arms, top, bottom, margin, *, cycle):
    if any(not isinstance(arm, BindingRateObservation) for arm in arms):
        raise TypeError("supply BindingRateObservation arms")
    if any(arm.context != arms[0].context for arm in arms):
        raise ValueError("all kinetic arms must share a binding context")
    if cycle:
        base, single_a, single_b, paired = (arm.ligand for arm in arms)
        if not (
            (base == single_a and single_b == paired)
            or (base == single_b and single_a == paired)
        ):
            raise ValueError("a changed ligand must follow one complete mutation axis")
    elif arms[0].ligand != arms[1].ligand:
        raise ValueError("a rate contrast must share the same ligand")
    if len({arm.condition for arm in arms}) != len(arms):
        raise ValueError("kinetic arm labels must be distinct")
    neutral = _neutral_margin(margin)
    on_top = tuple(arms[i].association for i in top)
    on_bottom = tuple(arms[i].association for i in bottom)
    off_top = tuple(arms[i].dissociation for i in top)
    off_bottom = tuple(arms[i].dissociation for i in bottom)
    on = _log_ratio(on_top, on_bottom)
    off = _log_ratio(off_top, off_bottom)
    kd = _log_ratio((*off_top, *on_bottom), (*off_bottom, *on_top))
    criteria = []
    if on is not None or off is not None:
        criteria.append(
            (_BINDING_RATES, "matched log-ratios of elementary binding rates")
        )
        if cycle:
            criteria.append((EPISTASIS, "four-arm nonadditivity on the log-rate scale"))
    return BindingRateContrast(
        arms,
        on,
        off,
        kd,
        tuple(_direction(q, neutral) for q in (on, off, kd)),
        neutral,
        attribution=record(
            "assess_kinetic_mutant_cycle" if cycle else "compare_binding_rates",
            *criteria,
        ),
    )


def compare_binding_rates(
    reference: BindingRateObservation,
    perturbed: BindingRateObservation,
    *,
    log_margin: float = 0.0,
) -> BindingRateContrast:
    """Return perturbed/reference log-ratios of on-rate, off-rate and Kd.

    The Kd contrast is log(off ratio) minus log(on ratio). Evaluate it
    directly as a ratio of products so exactly compensated rates cancel.
    Report direction only when an enclosing interval resolves the margin.
    """
    return _contrast((reference, perturbed), (1,), (0,), log_margin, cycle=False)


def assess_kinetic_mutant_cycle(
    reference: BindingRateObservation,
    first: BindingRateObservation,
    second: BindingRateObservation,
    double: BindingRateObservation,
    *,
    log_margin: float = 0.0,
) -> BindingRateContrast:
    """Compute ln(double × reference / (first × second)) for each rate and Kd.

    The caller declares the four exact matched arms. One axis can be a
    change of ligand if its two arms use that same ligand. The cycle can
    retain a dissociation term when an association arm is missing. Independent
    rate fitting and a mechanistic route are outside this comparison.
    """
    return _contrast(
        (reference, first, second, double), (3, 0), (1, 2), log_margin, cycle=True
    )


def predict_binding_fraction(
    rates: BindingRateObservation,
    *,
    free_ligand: ThermodynamicQuantity,
    initial_fraction: float,
    delay: ThermodynamicQuantity,
) -> BindingFractionPrediction:
    """Predict an elementary bound fraction with maintained free ligand.

    A zero free concentration is an ideal washout with negligible
    reassociation. A positive free concentration gives the reversible
    two-state process with forward rate k_on times free concentration.
    The result is unresolved when required rates are missing.
    """
    if not isinstance(rates, BindingRateObservation):
        raise TypeError("supply BindingRateObservation")
    concentration = _fixed_quantity(free_ligand, _KD_UNIT, "free ligand")
    start = _finite(initial_fraction, "initial fraction")
    seconds = _fixed_quantity(delay, "s", "delay")
    if concentration < 0 or seconds < 0 or not 0 <= start <= 1:
        raise ValueError(
            "supply nonnegative concentration and delay and a fraction in [0, 1]"
        )
    off, on = rates.dissociation, rates.association
    outcome = None
    if seconds == 0:
        outcome = ThermodynamicQuantity(start, "dimensionless", (start, start))
    elif not concentration and off is not None:
        bounds = None
        if off.bounds is not None:
            bounds = tuple(start * exp(-k * seconds) for k in reversed(off.bounds))
        outcome = ThermodynamicQuantity(
            start * exp(-off.value * seconds), "dimensionless", bounds
        )
    elif concentration and on is not None and off is not None:
        bounds = (
            None if on.bounds is None else tuple(k * concentration for k in on.bounds)
        )
        forward = ThermodynamicQuantity(on.value * concentration, _OFF_UNIT, bounds)
        _require_positive_quantity(forward, _OFF_UNIT)
        outcome = _fraction(forward, off, start=start, seconds=seconds)
    criteria = (
        ()
        if outcome is None or seconds == 0
        else ((RELAXATION, "fixed-ligand two-state relaxation or ideal washout"),)
    )
    return BindingFractionPrediction(
        rates,
        free_ligand,
        start,
        delay,
        outcome,
        attribution=record("predict_binding_fraction", *criteria),
    )
