"""Interpret an equilibrium binding polynomial for two sites and one ligand."""

from dataclasses import dataclass
from fractions import Fraction
from math import exp, fsum, isclose, isfinite, log, log1p, nextafter, sqrt

from ._ackredit import CitedResult, record
from .functional_modulation import _finite, _text
from .thermodynamic_coupling import (
    _GAS_CONSTANT,
    BindingCycleContext,
    ThermodynamicQuantity,
)

_ADAIR = {
    "id": "doi:10.1016/s0021-9258(18)85018-9",
    "type": "article",
    "title": "The hemoglobin system. VI. The oxygen dissociation curve of hemoglobin",
    "authors": ["Adair, Gilbert S."],
    "journal": "Journal of Biological Chemistry",
    "year": 1925,
    "volume": "63",
    "pages": "529--545",
    "doi": "10.1016/S0021-9258(18)85018-9",
}


@dataclass(frozen=True)
class StepwiseDimerBinding:
    """Two macroscopic sequential Kd values for a single, already formed dimer."""

    context: BindingCycleContext
    ligand: str
    first_kd: ThermodynamicQuantity
    second_kd: ThermodynamicQuantity
    provenance: str

    def __post_init__(self):
        if not isinstance(self.context, BindingCycleContext):
            raise TypeError("supply a BindingCycleContext")
        _text(self.ligand, "ligand")
        _text(self.provenance, "stepwise binding provenance")
        for row in (self.first_kd, self.second_kd):
            if not isinstance(row, ThermodynamicQuantity) or row.unit != "mol/L":
                raise ValueError(
                    "stepwise Kd values require ThermodynamicQuantity in mol/L"
                )
            if (row.bounds or (row.value,))[0] <= 0:
                raise ValueError("stepwise Kd values and their bounds must be positive")


@dataclass(frozen=True)
class DimerCooperativity(CitedResult):
    """Coupling relative to equivalent independent sites, with explicit bounds."""

    binding: StepwiseDimerBinding
    stepwise_kd_ratio: float
    association_factor: float
    association_factor_bounds: tuple[float, float]
    coupling_kj_mol: float
    direction: str
    independent_site_kd_mol_l: tuple[float, float] | None


@dataclass(frozen=True)
class DimerOccupancy(CitedResult):
    """Point-model fractions for zero, one and two ligands per dimer."""

    binding: StepwiseDimerBinding
    free_ligand_mol_l: float
    total_ligand_mol_l: float | None
    total_dimer_mol_l: float | None
    fractions: tuple[float, float, float]


@dataclass(frozen=True)
class DimerPopulationCoupling(CitedResult):
    """Binding-polynomial interaction from one measured equilibrium distribution."""

    context: BindingCycleContext
    ligand: str
    provenance: str
    fractions: tuple[float | None, float | None, float | None]
    minimum_resolved_fraction: float
    association_factor: float | None
    status: str


def _representable(ratio):
    try:
        value = float(ratio)
    except OverflowError as exc:
        raise ValueError(
            "coupling ratio is outside the positive finite float range"
        ) from exc
    if not isfinite(value) or value <= 0:
        raise ValueError("coupling ratio is outside the positive finite float range")
    return value


def _outward(ratio, *, upper):
    value = _representable(ratio)
    if Fraction(value) < ratio if upper else Fraction(value) > ratio:
        value = nextafter(value, float("inf") if upper else 0)
    if not isfinite(value) or value <= 0:
        raise ValueError("coupling bounds are outside the positive finite float range")
    return value


def assess_dimer_cooperativity(binding: StepwiseDimerBinding) -> DimerCooperativity:
    """Compare the stepwise affinities with a two-equivalent-site null.

    Relative association is 4 Kd1 / Kd2. Interpret it as microscopic
    coupling only under site equivalence in the vacant dimer. Propagate the
    supplied Kd box as enclosing bounds. A feasible independent affinity
    pair reconstructs the point binding polynomial, including the equal
    pair at the null. The affinity fit alone does not identify site labels.
    """
    if not isinstance(binding, StepwiseDimerBinding):
        raise TypeError("supply StepwiseDimerBinding")
    first, second = binding.first_kd, binding.second_kd
    f, s = (Fraction(str(row.value)) for row in (first, second))
    lo1, hi1 = (Fraction(str(value)) for value in first.bounds or (first.value,) * 2)
    lo2, hi2 = (Fraction(str(value)) for value in second.bounds or (second.value,) * 2)
    alpha = 4 * f / s
    lower, upper = 4 * lo1 / hi2, 4 * hi1 / lo2
    factor = _representable(alpha)
    log_factor = log1p(float(alpha - 1)) if 0.5 < factor < 1.5 else log(factor)
    coupling = -_GAS_CONSTANT * binding.context.temperature.value * log_factor
    if not isfinite(coupling):
        raise ValueError("coupling energy is outside the finite float range")
    if lower > 1:
        direction = "enhanced"
    elif upper < 1:
        direction = "weakened"
    elif lower == upper == 1:
        direction = "neutral"
    else:
        direction = "unresolved"
    alternative = None
    if alpha <= 1:
        relative_weak = (1 + sqrt(float(1 - alpha))) / 2
        alternative = (first.value / relative_weak, second.value * relative_weak)
    return DimerCooperativity(
        binding,
        _representable(s / f),
        factor,
        (_outward(lower, upper=False), _outward(upper, upper=True)),
        coupling,
        direction,
        alternative,
        attribution=record(
            "assess_dimer_cooperativity",
            (_ADAIR, "two-site binding polynomial and equivalent-site multiplicity"),
        ),
    )


def _fractions(free, first, second):
    if free == 0:
        return (1.0, 0.0, 0.0)
    free_log = log(free)
    logs = (0, free_log - log(first), 2 * free_log - log(first) - log(second))
    scale = max(logs)
    weights = tuple(exp(term - scale) for term in logs)
    total = fsum(weights)
    return tuple(w / total for w in weights)


def _concentration(value, name):
    value = _finite(value, name)
    if value < 0:
        raise ValueError(f"{name} must be nonnegative in mol/L")
    return value


def predict_dimer_occupancy(
    binding: StepwiseDimerBinding,
    *,
    free_ligand_mol_l=None,
    total_ligand_mol_l=None,
    total_dimer_mol_l=None,
) -> DimerOccupancy:
    """Use point Kd values and either free ligand or a closed mass balance.

    The mass balance uses total concentration of dimers, with no other
    ligand sinks or receptor species. Free ligand plus the bound ligand
    concentration equals the supplied total. Fractions retain the 0, 1, 2
    occupancy axis. Kd bounds are retained in the input and are not swept.
    """
    if not isinstance(binding, StepwiseDimerBinding):
        raise TypeError("supply StepwiseDimerBinding")
    first, second = binding.first_kd.value, binding.second_kd.value
    if free_ligand_mol_l is not None:
        if total_ligand_mol_l is not None or total_dimer_mol_l is not None:
            raise ValueError("choose free ligand or both totals")
        free = _concentration(free_ligand_mol_l, "free ligand")
        total = dimer = None
    else:
        if total_ligand_mol_l is None or total_dimer_mol_l is None:
            raise ValueError("choose free ligand or both totals")
        total = _concentration(total_ligand_mol_l, "total ligand")
        dimer = _concentration(total_dimer_mol_l, "total dimer")
        free = total
        if total and dimer:
            low, high = log(nextafter(0, 1)), log(total)
            for _ in range(70):
                midpoint = (low + high) / 2
                free = min(total, exp(midpoint))
                _, p1, p2 = _fractions(free, first, second)
                if dimer * (p1 + 2 * p2) > total - free:
                    high = midpoint
                else:
                    low = midpoint
            if not isclose(
                dimer
                * sum(i * p for i, p in enumerate(_fractions(free, first, second))),
                total - free,
                rel_tol=1e-10,
                abs_tol=total * 1e-12,
            ):
                raise ValueError(
                    "mass balance could not be resolved at floating-point precision"
                )
    return DimerOccupancy(
        binding,
        free,
        total,
        dimer,
        _fractions(free, first, second),
        attribution=record(
            "predict_dimer_occupancy",
            (_ADAIR, "normalized sequential occupancy weights"),
        ),
    )


def assess_dimer_population_coupling(
    context: BindingCycleContext,
    *,
    ligand: str,
    fractions: tuple[float | None, float | None, float | None],
    provenance: str,
    minimum_resolved_fraction: float = 0,
) -> DimerPopulationCoupling:
    """Infer 4 p0 p2 / p1² from one equilibrium sample with resolved populations.

    Use mutually exclusive counts aggregated by number of bound ligands.
    The unknown free concentration cancels. Missing, zero or detection-
    limited states leave the ratio unresolved.
    """
    if not isinstance(context, BindingCycleContext):
        raise TypeError("supply a BindingCycleContext")
    _text(ligand, "ligand")
    _text(provenance, "population provenance")
    minimum = _finite(minimum_resolved_fraction, "minimum resolved fraction")
    if not 0 <= minimum < 1:
        raise ValueError("minimum resolved fraction must lie in [0, 1)")
    if not isinstance(fractions, (tuple, list)) or len(fractions) != 3:
        raise ValueError(
            "supply populations for zero, one and two bound ligands in order"
        )
    rows = tuple(None if p is None else _finite(p, "population") for p in fractions)
    known = [p for p in rows if p is not None]
    if any(not 0 <= p <= 1 for p in known) or fsum(known) > 1 + 1e-12:
        raise ValueError("known fractions must lie on the population simplex")
    if len(known) == 3 and not isclose(fsum(known), 1, rel_tol=0, abs_tol=1e-12):
        raise ValueError("complete fractions must sum to one")
    alpha = None
    criteria = ()
    if len(known) == 3 and all(p > minimum for p in known):
        p0, p1, p2 = (Fraction(str(p)) for p in rows)
        alpha = _representable((4 * p0 * p2) / (p1 * p1))
        criteria = (
            (_ADAIR, "free ligand cancels in the stoichiometric occupancy odds"),
        )
    return DimerPopulationCoupling(
        context,
        ligand,
        provenance,
        rows,
        minimum,
        alpha,
        "resolved" if alpha is not None else "insufficient_population_support",
        attribution=record("assess_dimer_population_coupling", *criteria),
    )
