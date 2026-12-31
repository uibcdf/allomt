"""State-specific diagnosis of an observed four-ligand thermodynamic cycle."""

from dataclasses import dataclass
from fractions import Fraction

from ._ackredit import CitedResult, record
from ._private.validation import _sequence
from ._references import SUBSTITUENT_POPULATIONS
from .functional_modulation import _finite, _text
from .mechanism_planning import _distribution
from .substituent_population import SubstituentPopulationLinkage


@dataclass(frozen=True)
class StateNonadditivity:
    state: str
    transition_weight: float
    observed_double_population: float
    state_nonadditivity: float | None
    contribution: float
    status: str


@dataclass(frozen=True)
class SubstituentNonadditivityDiagnosis(CitedResult):
    prediction: SubstituentPopulationLinkage
    observed_nonadditivity: float
    observed_double: tuple[tuple[str, float], ...]
    provenance: str
    states: tuple[StateNonadditivity, ...]
    status: str


def decompose_substituent_nonadditivity(
    prediction,
    *,
    observed_nonadditivity,
    observed_double,
    provenance,
):
    """Use all four ligands to diagnose gamma_i = gamma*x_AB*x_S/(x_A*x_B).

    Sum((x_A*x_B/x_S)*gamma_i) reconstructs the observed gamma on supported
    states. This Boulton et al. decomposition tests within-state additivity;
    it is not a forecast of the fourth ligand. Supply observed populations on
    the prediction's exact state definitions and matched thermodynamic context.
    Calibration and measurement uncertainties are not propagated here.
    """
    if not isinstance(prediction, SubstituentPopulationLinkage):
        raise TypeError("supply a SubstituentPopulationLinkage")
    _text(provenance, "observed cycle provenance and context match")
    gamma = _finite(observed_nonadditivity, "observed nonadditivity")
    if gamma <= 0:
        raise ValueError("observed nonadditivity must be positive")
    observed = _sequence(observed_double, "observed double populations")
    ids = tuple(row.state for row in prediction.states)
    if (
        any(len(row) != 2 for row in observed)
        or tuple(row[0] for row in observed) != ids
    ):
        raise ValueError(
            "observed states must match the prediction's ordered identities"
        )
    double = _distribution(tuple(row[1] for row in observed))
    columns = tuple(
        _distribution(tuple(getattr(row, field) for row in prediction.states))
        for field in ("scaffold_bound", "first_bound", "second_bound")
    )
    exact = tuple(tuple(Fraction(p) for p in col) for col in columns)
    exact = tuple(tuple(p / sum(col) for p in col) for col in exact)
    results = []
    for i, state in enumerate(ids):
        if exact[0][i] <= 0:
            raise ValueError("every state requires positive scaffold support")
        weight = exact[1][i] * exact[2][i] / exact[0][i]
        contribution = Fraction(gamma) * Fraction(double[i])
        state_gamma = contribution / weight if weight else None

        def represent(value):
            result = _finite(float(value), "state nonadditivity")
            if value and not result:
                raise ValueError("positive state term underflows floating-point range")
            return result

        results.append(
            StateNonadditivity(
                state,
                represent(weight),
                double[i],
                None if state_gamma is None else represent(state_gamma),
                represent(contribution),
                "resolved"
                if weight
                else "unsupported_observation"
                if contribution
                else "unidentified",
            )
        )
    status = (
        "unsupported_observation"
        if any(row.status == "unsupported_observation" for row in results)
        else "diagnosed"
    )
    return SubstituentNonadditivityDiagnosis(
        prediction,
        gamma,
        tuple(zip(ids, double, strict=True)),
        provenance,
        tuple(results),
        status,
        attribution=record(
            "decompose_substituent_nonadditivity",
            (
                SUBSTITUENT_POPULATIONS,
                "observed four-ligand state-specific nonadditivity decomposition",
            ),
        ),
    )
