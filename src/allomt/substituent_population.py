"""Predict ligand-substituent nonadditivity from saturated state populations."""

from dataclasses import dataclass

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import SUBSTITUENT_POPULATIONS
from .functional_modulation import _finite, _text
from .population_linkage import _population_ratio
from .thermodynamic_coupling import BindingCycleContext


@dataclass(frozen=True)
class SubstituentPopulationState:
    """One shared state for scaffold-, first- and second-substituted complexes.

    Each ensemble is saturated by a different chemical ligand at the same site;
    none denotes a ligand-free ensemble or simultaneous two-ligand occupancy.
    """

    state: str
    definition: str
    scaffold_bound: float
    first_bound: float
    second_bound: float
    provenance: str

    def __post_init__(self):
        for name in ("state", "definition", "provenance"):
            _text(getattr(self, name), name)
        for name in ("scaffold_bound", "first_bound", "second_bound"):
            value = _finite(getattr(self, name), name)
            if not 0 <= value <= 1:
                raise ValueError("state probabilities must lie in [0, 1]")
            if name == "scaffold_bound" and value == 0:
                raise ValueError("every state needs positive scaffold-bound support")
            object.__setattr__(self, name, value)


@dataclass(frozen=True)
class SubstituentPopulationLinkage(CitedResult):
    """Transition-only nonadditivity assuming state-specific binding additivity."""

    context: BindingCycleContext
    scaffold: str
    first_substitution: str
    second_substitution: str
    states: tuple[SubstituentPopulationState, ...]
    assumptions: str
    nonadditivity_ratio: float
    double_substituted: tuple[tuple[str, float], ...] | None
    status: str


def predict_substituent_population_linkage(
    context,
    *,
    scaffold,
    first_substitution,
    second_substitution,
    states,
    assumptions,
):
    """Apply Boulton et al. Eq. 3: gamma = sum(x_A * x_B / x_scaffold).

    Assume an exhaustive shared equilibrium state basis and additive binding
    free-energy contributions within every state (K_AB*K_S=K_A*K_B). The output
    predicts Kbar_AB*Kbar_S/(Kbar_A*Kbar_B) from three saturated populations and
    the fourth population proportional to x_A*x_B/x_S. No fourth affinity or
    population enters the forecast. Compare those separately to test the model.
    State-specific nonadditivity, altered conformational definitions and missing
    reference support invalidate this restricted model. A numerical forecast
    does not certify the model assumptions or independence of input calibration.
    """
    if not isinstance(context, BindingCycleContext):
        raise TypeError("supply a BindingCycleContext")
    for name, value in (
        ("scaffold", scaffold),
        ("first substitution", first_substitution),
        ("second substitution", second_substitution),
        ("assumptions", assumptions),
    ):
        _text(value, name)
    if first_substitution == second_substitution:
        raise ValueError("substitution identities must be distinct")
    states = _sequence(states, "substituent populations")
    if not states or any(
        not isinstance(row, SubstituentPopulationState) for row in states
    ):
        raise TypeError("supply nonempty SubstituentPopulationState records")
    if len({row.state for row in states}) != len(states):
        raise ValueError("state identities must be unique")
    ratio, joint = _population_ratio(
        tuple(
            tuple(getattr(row, field) for row in states)
            for field in ("scaffold_bound", "first_bound", "second_bound")
        )
    )
    double = (
        None
        if joint is None
        else tuple((row.state, p) for row, p in zip(states, joint, strict=True))
    )
    return SubstituentPopulationLinkage(
        context,
        scaffold,
        first_substitution,
        second_substitution,
        states,
        assumptions,
        ratio,
        double,
        "predicted" if joint is not None else "no_joint_support",
        attribution=record(
            "predict_substituent_population_linkage",
            (
                SUBSTITUENT_POPULATIONS,
                "transition-only substituent nonadditivity, Eq. 3",
            ),
        ),
    )
