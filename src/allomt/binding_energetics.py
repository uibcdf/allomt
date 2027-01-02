"""Compare enthalpy and entropy terms in matched binding measurements."""

from dataclasses import dataclass

from ._ackredit import CitedResult, record
from ._references import LINKAGE
from .functional_modulation import _direction, _neutral_margin, _text
from .thermodynamic_coupling import (
    _GAS_CONSTANT,
    BindingCycleContext,
    ThermodynamicQuantity,
    _difference,
    _kd_energy,
)


@dataclass(frozen=True)
class BindingEnergeticsObservation:
    """A measured binding state with Kd in mol/L and energy terms in kJ/mol."""

    context: BindingCycleContext
    ligand: str
    condition: str
    kd: ThermodynamicQuantity
    enthalpy: ThermodynamicQuantity
    minus_t_entropy: ThermodynamicQuantity
    provenance: str

    def __post_init__(self):
        if not isinstance(self.context, BindingCycleContext):
            raise TypeError("supply a BindingCycleContext")
        if self.context.standard_state != "1 mol/L":
            raise ValueError("use the 1 mol/L binding standard state")
        for name in ("ligand", "condition", "provenance"):
            _text(getattr(self, name), name)
        for name, unit in (
            ("kd", "mol/L"),
            ("enthalpy", "kJ/mol"),
            ("minus_t_entropy", "kJ/mol"),
        ):
            row = getattr(self, name)
            if not isinstance(row, ThermodynamicQuantity) or row.unit != unit:
                raise ValueError(f"{name} requires ThermodynamicQuantity in {unit}")
        if (self.kd.bounds or (self.kd.value,))[0] <= 0:
            raise ValueError("Kd and its bounds must be positive")


@dataclass(frozen=True)
class BindingEnergeticsContrast(CitedResult):
    """Perturbed-minus-reference estimates, box directions and point closure."""

    reference: BindingEnergeticsObservation
    perturbed: BindingEnergeticsObservation
    free_energy_change: ThermodynamicQuantity
    enthalpy_change: ThermodynamicQuantity
    entropy_term_change: ThermodynamicQuantity
    component_directions: tuple[str, str, str]
    point_closure_residuals_kj_mol: tuple[float, float]
    point_closure_within_tolerance: tuple[bool, bool]
    closure_tolerance_kj_mol: float


def compare_binding_energetics(
    reference: BindingEnergeticsObservation,
    perturbed: BindingEnergeticsObservation,
    *,
    closure_tolerance_kj_mol: float,
    neutral_margin_kj_mol: float = 0,
) -> BindingEnergeticsContrast:
    """Compare affinity, reported enthalpy and total entropy term on one basis.

    Require the exact shared context and ligand with distinct condition labels.
    The caller supplies the tolerance for printed or numerical closure.
    Compare RT ln(Kd / 1 M) with H + (-T S) for each point estimate.
    Input bounds give conservative component directions without assuming
    independent fit errors. An unresolved or inconsistent contrast remains
    visible. The partition does not infer conformational entropy.
    """
    if not all(
        isinstance(row, BindingEnergeticsObservation) for row in (reference, perturbed)
    ):
        raise TypeError("supply two BindingEnergeticsObservation records")
    if reference.context != perturbed.context or reference.ligand != perturbed.ligand:
        raise ValueError("require one matched binding context and ligand")
    if reference.condition == perturbed.condition:
        raise ValueError("condition labels must differ")
    tolerance = _neutral_margin(closure_tolerance_kj_mol)
    neutral = _neutral_margin(neutral_margin_kj_mol)
    rt = _GAS_CONSTANT * reference.context.temperature.value
    energy = _kd_energy(rt, (perturbed.kd,), (reference.kd,))
    enthalpy = _difference(perturbed.enthalpy, reference.enthalpy)
    entropy_term = _difference(perturbed.minus_t_entropy, reference.minus_t_entropy)
    standard = ThermodynamicQuantity(1, "mol/L")
    residuals = tuple(
        _kd_energy(rt, (row.kd,), (standard,)).value
        - (row.enthalpy.value + row.minus_t_entropy.value)
        for row in (reference, perturbed)
    )
    return BindingEnergeticsContrast(
        reference,
        perturbed,
        energy,
        enthalpy,
        entropy_term,
        tuple(_direction(q, neutral) for q in (energy, enthalpy, entropy_term)),
        residuals,
        tuple(abs(value) <= tolerance for value in residuals),
        tolerance,
        attribution=record(
            "compare_binding_energetics",
            (LINKAGE, "binding free-energy contrast from the matched Kd ratio"),
        ),
    )
