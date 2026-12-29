"""Compare conditional equilibrium binding in a two-ligand thermodynamic cycle."""

from collections.abc import Iterable
from dataclasses import dataclass
from decimal import Context, Decimal, localcontext
from fractions import Fraction
from math import prod
from typing import Literal

from ._ackredit import CitedResult, record
from ._references import BINDING_SOURCES, LINKAGE, data_sources
from .functional_modulation import _direction, _enclosing_bounds, _finite, _text

_ENERGY_UNIT = "kJ/mol"
_BINDING_UNITS = {
    "dissociation_constant": "mol/L",
    "standard_binding_free_energy": _ENERGY_UNIT,
}
# Exact SI product of the Avogadro and Boltzmann constants in kJ/(mol K).
_GAS_CONSTANT = 0.00831446261815324
_Endpoint = Literal["dissociation_constant", "standard_binding_free_energy"]
_AffinityOutcome = Literal[
    "stronger_binding", "weaker_binding", "within_margin", "unresolved", "missing_path"
]
_ClosureOutcome = Literal[
    "within_tolerance", "inconsistent", "unresolved", "missing_path"
]
_AFFINITY_OUTCOMES = {
    "decreased": "stronger_binding",
    "increased": "weaker_binding",
    "within_margin": "within_margin",
    "unresolved": "unresolved",
    "missing_conditions": "missing_path",
}
_CLOSURE_OUTCOMES = {
    "decreased": "inconsistent",
    "increased": "inconsistent",
    "within_margin": "within_tolerance",
    "unresolved": "unresolved",
    "missing_conditions": "missing_path",
}


@dataclass(frozen=True)
class ThermodynamicQuantity:
    """Scalar value with explicit units and optional enclosing bounds in those units."""

    value: float
    unit: str
    bounds: tuple[float, float] | None = None

    def __post_init__(self):
        _text(self.unit, "thermodynamic quantity unit")
        value = _finite(self.value, "thermodynamic quantity value")
        object.__setattr__(self, "value", value)
        object.__setattr__(
            self, "bounds", _enclosing_bounds(value, self.bounds, "quantity")
        )


def _fixed_quantity(quantity, unit, label):
    if not isinstance(quantity, ThermodynamicQuantity):
        raise TypeError(f"{label} requires a ThermodynamicQuantity")
    if quantity.unit != unit or quantity.bounds is not None:
        raise ValueError(f"{label} must be a fixed value in {unit}")
    return quantity.value


@dataclass(frozen=True)
class BindingCycleContext:
    """Target, shared equilibrium conditions and declared thermodynamic convention."""

    target: str
    conditions: str
    temperature: ThermodynamicQuantity
    standard_state: str

    def __post_init__(self):
        for name in ("target", "conditions", "standard_state"):
            _text(getattr(self, name), name)
        if _fixed_quantity(self.temperature, "K", "temperature") <= 0:
            raise ValueError("temperature must be strictly positive")


@dataclass(frozen=True)
class ConditionalBinding:
    """An equilibrium binding estimate at a named occupancy of the partner site.

    A null `occupied_by` denotes a vacant partner site. A ligand identity denotes
    the fully occupied state in the stated equilibrium experiment or model.
    Supply equilibrium dissociation constants in mol/L or standard binding free
    energies in kJ/mol, with the conditions and supporting source.
    """

    context: BindingCycleContext
    ligand: str
    occupied_by: str | None
    endpoint: _Endpoint
    estimate: ThermodynamicQuantity
    provenance: str

    def __post_init__(self):
        if not isinstance(self.context, BindingCycleContext):
            raise TypeError("conditional binding requires a BindingCycleContext")
        _text(self.ligand, "binding ligand")
        _text(self.provenance, "binding estimate provenance")
        if self.occupied_by is not None:
            _text(self.occupied_by, "occupying ligand")
            if self.occupied_by == self.ligand:
                raise ValueError("the occupant and binding ligand must be distinct")
        _text(self.endpoint, "binding endpoint")
        unit = _BINDING_UNITS.get(self.endpoint)
        if unit is None:
            raise ValueError(
                "use an equilibrium dissociation constant or standard binding free energy"
            )
        if not isinstance(self.estimate, ThermodynamicQuantity):
            raise TypeError("binding estimate requires a ThermodynamicQuantity")
        if self.estimate.unit != unit:
            raise ValueError(f"{self.endpoint} must be supplied in {unit}")
        if self.endpoint == "dissociation_constant":
            lower = (
                self.estimate.value
                if self.estimate.bounds is None
                else self.estimate.bounds[0]
            )
            if lower <= 0:
                raise ValueError(
                    "dissociation constants and their bounds must be positive"
                )


@dataclass(frozen=True)
class CouplingPath:
    """One binding direction with its original conditional estimates."""

    ligand: str
    partner: str
    partner_free: ConditionalBinding | None
    partner_bound: ConditionalBinding | None
    coupling_free_energy: ThermodynamicQuantity | None
    affinity: _AffinityOutcome


@dataclass(frozen=True)
class ThermodynamicCoupling(CitedResult):
    """Both binding directions and their reciprocal closure evidence."""

    context: BindingCycleContext
    probe_path: CouplingPath
    modulator_path: CouplingPath
    cycle_residual: ThermodynamicQuantity | None
    closure: _ClosureOutcome
    neutral_margin: ThermodynamicQuantity
    closure_tolerance: ThermodynamicQuantity


def _kd_energy(thermal_energy, numerators, denominators):
    """Evaluate RT log of a Kd ratio or a ratio of two ratios."""

    def product(terms, endpoint):
        return prod(
            Fraction(q.value if endpoint is None else q.bounds[endpoint]) for q in terms
        )

    def energy(top=None, bottom=None):
        ratio = product(numerators, top) / product(denominators, bottom)
        value = Decimal(ratio.numerator) / Decimal(ratio.denominator)
        return thermal_energy * float(value.ln())

    # Two binary64 significands give up to 106 bits per product. Keep
    # extra digits for nearly equal products and avoid float range limits.
    with localcontext(Context(prec=50)):
        bounds = None
        if all(q.bounds is not None for q in (*numerators, *denominators)):
            bounds = (energy(0, 1), energy(1, 0))
        return ThermodynamicQuantity(energy(), _ENERGY_UNIT, bounds)


def _difference(after, before):
    bounds = None
    if after.bounds is not None and before.bounds is not None:
        bounds = (
            after.bounds[0] - before.bounds[1],
            after.bounds[1] - before.bounds[0],
        )
    return ThermodynamicQuantity(after.value - before.value, _ENERGY_UNIT, bounds)


def _assess_path(ligand, partner, records, thermal_energy, margin):
    free, bound = records[ligand, None], records[ligand, partner]
    energy = None
    if free is not None and bound is not None:
        if free.endpoint != bound.endpoint:
            raise ValueError(
                "one binding path requires the same endpoint in both states"
            )
        if free.endpoint == "dissociation_constant":
            energy = _kd_energy(thermal_energy, (bound.estimate,), (free.estimate,))
        else:
            energy = _difference(bound.estimate, free.estimate)
    return CouplingPath(
        ligand,
        partner,
        free,
        bound,
        energy,
        _AFFINITY_OUTCOMES[_direction(energy, margin)],
    )


def assess_thermodynamic_coupling(
    context: BindingCycleContext,
    *,
    probe: str,
    modulator: str,
    observations: Iterable[ConditionalBinding],
    neutral_margin: ThermodynamicQuantity | None = None,
    closure_tolerance: ThermodynamicQuantity | None = None,
) -> ThermodynamicCoupling:
    """Quantify how each ligand changes the other's equilibrium binding affinity.

    Supply up to four observations around the same receptor and partner-site
    occupancy cycle. Each path measures occupied minus vacant binding free
    energy, or `RT * ln(Kd_occupied / Kd_vacant)`. Negative energy indicates
    stronger binding. Reciprocal closure is probe coupling minus modulator
    coupling in kJ/mol. For two Kd paths the residual uses the log of
    their ratio of ratios before rounding the individual energies.
    The original estimates and missing observations are
    retained. The closure residual is available when both paths are available.

    The caller's optional bounds must jointly enclose the contributing
    estimates. Monotonic interval arithmetic propagates them without an
    independence assumption. A missing bound preserves the point estimate
    with unresolved affinity or closure. Classification requires the entire
    interval to fall on one side of, or within, the applicable tolerance.
    Both tolerances are nonnegative fixed quantities in kJ/mol and default to
    zero. Any shared fit or assumptions behind both paths remain part of
    the source provenance.
    """
    if not isinstance(context, BindingCycleContext):
        raise TypeError("thermodynamic coupling requires a BindingCycleContext")
    _text(probe, "probe")
    _text(modulator, "modulator")
    if probe == modulator:
        raise ValueError("probe and modulator must be distinct")
    if neutral_margin is None:
        neutral_margin = ThermodynamicQuantity(0, _ENERGY_UNIT)
    if closure_tolerance is None:
        closure_tolerance = ThermodynamicQuantity(0, _ENERGY_UNIT)
    margin = _fixed_quantity(neutral_margin, _ENERGY_UNIT, "neutral margin")
    tolerance = _fixed_quantity(closure_tolerance, _ENERGY_UNIT, "closure tolerance")
    if min(margin, tolerance) < 0:
        raise ValueError("both tolerances must be nonnegative")

    records = dict.fromkeys(
        ((probe, None), (probe, modulator), (modulator, None), (modulator, probe))
    )
    for observation in observations:
        if not isinstance(observation, ConditionalBinding):
            raise TypeError("cycle observations must be ConditionalBinding instances")
        if observation.context != context:
            raise ValueError(
                "cycle observations must share the declared binding context"
            )
        key = observation.ligand, observation.occupied_by
        if key not in records:
            raise ValueError(
                "binding ligand and occupant must identify a state of this cycle"
            )
        if records[key] is not None:
            raise ValueError(
                "each conditional binding state must have at most one estimate"
            )
        records[key] = observation

    thermal_energy = _GAS_CONSTANT * context.temperature.value
    forward = _assess_path(probe, modulator, records, thermal_energy, margin)
    reciprocal = _assess_path(modulator, probe, records, thermal_energy, margin)
    residual = None
    if (
        forward.coupling_free_energy is not None
        and reciprocal.coupling_free_energy is not None
    ):
        if (
            forward.partner_free.endpoint
            == reciprocal.partner_free.endpoint
            == "dissociation_constant"
        ):
            residual = _kd_energy(
                thermal_energy,
                (forward.partner_bound.estimate, reciprocal.partner_free.estimate),
                (forward.partner_free.estimate, reciprocal.partner_bound.estimate),
            )
        else:
            residual = _difference(
                forward.coupling_free_energy, reciprocal.coupling_free_energy
            )
    return ThermodynamicCoupling(
        context,
        forward,
        reciprocal,
        residual,
        _CLOSURE_OUTCOMES[_direction(residual, tolerance)],
        neutral_margin,
        closure_tolerance,
        attribution=record(
            "assess_thermodynamic_coupling",
            (LINKAGE, "four-state thermodynamic linkage cycle"),
            sources=data_sources(records.values(), BINDING_SOURCES),
        ),
    )
