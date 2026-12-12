"""Compare two predictions for phosphorylated Aurora A with the published TPX2 fit."""

import argparse
import json
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path

from allomt import (
    FunctionalAssay,
    FunctionalReadout,
    StatePopulation,
    StatePopulationContext,
    ThermodynamicQuantity,
    assess_functional_modulation,
    compare_state_populations,
)

_VALIDATION = Path(__file__).resolve().parents[1] / "devguide/validation"
_PROTOCOL = _VALIDATION / "aurora_a_tpx2_pilot_protocol.json"
_BASELINE = _VALIDATION / "aurora_a_population_execution.json"


def _population(protocol, state, preparation, treatment, estimate):
    context = StatePopulationContext(
        protocol["target"],
        state,
        f"K224C/S283C TMR fit assigned to the {state}",
        f"{preparation} | {protocol['conditions']}",
    )
    source = f"{protocol['source']['doi']} | Table 1 | {preparation} | {state} | {treatment or 'apo'}"
    return StatePopulation(
        context, treatment, ThermodynamicQuantity(**estimate), source
    )


def _readout(population):
    if population is None:
        return None
    q = population.estimate
    return FunctionalReadout(q.value, q.unit, population.provenance, q.bounds)


def _predict(apo, shift):
    """Apply the earlier shift without access to the fourth observation."""
    bounds = None
    if apo.bounds is not None and shift.bounds is not None:
        bounds = tuple(a + b for a, b in zip(apo.bounds, shift.bounds, strict=True))
    return ThermodynamicQuantity(apo.value + shift.value, apo.unit, bounds)


def _score(prediction, residual, direction):
    return {
        "prediction": asdict(prediction),
        "observed_minus_predicted": asdict(residual) if residual is not None else None,
        "residual_direction": direction,
    }


def _compare(protocol, state, earlier, *, withhold):
    probe = protocol["probe"]
    first = _population(
        protocol, state, "unphosphorylated", None, earlier["reference_estimate"]
    )
    second = _population(
        protocol, state, "unphosphorylated", probe, earlier["treated_estimate"]
    )
    source = compare_state_populations(
        first.context, modulator=probe, observations=(first, second)
    )
    target = protocol["phosphorylated"][state]
    apo = _population(protocol, state, "phosphorylated", None, target["apo"])
    transferred = _predict(apo.estimate, source.change)

    observed = None
    if not withhold:
        observed = _population(protocol, state, "phosphorylated", probe, target["tpx2"])
    comparison = compare_state_populations(
        apo.context,
        modulator=probe,
        observations=(apo,) if observed is None else (apo, observed),
    )
    # The four-arm contrast is on the fitted fraction scale, with no activity data.
    contrast = assess_functional_modulation(
        FunctionalAssay(
            protocol["target"],
            first.context.state_definition,
            probe,
            "activation-loop phosphorylation",
            protocol["conditions"],
            "dimensionless",
        ),
        basal=_readout(first),
        probe_only=_readout(second),
        intervention_only=_readout(apo),
        combined=_readout(observed),
        neutral_margin=0,
    )
    return {
        "unphosphorylated": asdict(source),
        "phosphorylated": asdict(comparison),
        "apo_only": _score(apo.estimate, comparison.change, comparison.direction),
        "transfer": _score(transferred, contrast.modulation, contrast.direction),
    }


def run(*, withhold=False):
    """Replay the fixed inputs, optionally masking the phosphorylated TPX2 fits."""
    content = _PROTOCOL.read_bytes()
    protocol = json.loads(content)
    baseline = _BASELINE.read_bytes()
    if sha256(baseline).hexdigest() != protocol["unphosphorylated_receipt_sha256"]:
        raise ValueError("unphosphorylated Aurora A receipt has changed")
    earlier = json.loads(baseline)["population_shifts"]
    return {
        "case_id": protocol["case_id"],
        "role": protocol["role"],
        "source": protocol["source"],
        "sensitivity": protocol["sensitivity"],
        "primary": protocol["primary"],
        "comparison_withheld": withhold,
        "protocol_sha256": sha256(content).hexdigest(),
        "unphosphorylated_receipt_sha256": sha256(baseline).hexdigest(),
        "example_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "states": {
            state: _compare(protocol, state, earlier[state], withhold=withhold)
            for state in ("active loop", "inactive loop")
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON report path")
    parser.add_argument(
        "--withhold", action="store_true", help="Hide the phosphorylated TPX2 fits"
    )
    args = parser.parse_args()
    result = run(withhold=args.withhold)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
