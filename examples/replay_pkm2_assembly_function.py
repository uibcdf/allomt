"""Compare the published PKM2 evidence and replay a matched assembly-only model."""

import argparse
import json
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path

from replay_pkm2_assembly_distributions import _fraction, _labels, _read_distributions

from allomt import (
    AssemblyActivityModel,
    AssemblyDistribution,
    AssemblyDistributionContext,
    AssemblyFraction,
    AssemblyFunctionalContext,
    AssemblyFunctionalContrast,
    AssemblyState,
    FunctionalReadout,
    ThermodynamicQuantity,
    assess_assembly_function,
    compare_assembly_distributions,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/pkm2_assembly_function_protocol.json"
)


def _pkm2(protocol, folder):
    source = protocol["assembly_input"]
    content = (folder / source["file"]).read_bytes()
    if sha256(content).hexdigest() != source["sha256"]:
        raise ValueError("the pinned PKM2 assembly input has changed")
    assembly_protocol = json.loads(content)
    distributions = _read_distributions(assembly_protocol)
    comparison = compare_assembly_distributions(
        distributions[source["reference"]],
        distributions[source["treated"]],
        neutral_margin=_fraction(assembly_protocol["margin"]),
    )
    study = protocol["study"]
    assay = AssemblyFunctionalContext(
        **{
            key: study[key]
            for key in (
                "target",
                "conditions",
                "endpoint",
                "unit",
                "basis",
                "normalization",
            )
        }
    )
    labels = _labels(protocol["functional_exposures"])
    histories, observations = [], []
    for arm in ("reference", "treated"):
        row = protocol["functional_readouts"][arm]
        reading = row["kcat"]
        mean, width = reading["mean"], reading["spread"]
        histories.append(tuple(labels[key] for key in row["exposures"]))
        observations.append(
            FunctionalReadout(
                mean,
                reading["unit"],
                f"{study['functional_table']} | {row['source_row']}",
                (mean - width, mean + width),
            )
        )
    function = AssemblyFunctionalContrast(assay, *histories, *observations)
    return asdict(assess_assembly_function(comparison, observed=function))


def _analytic(config):
    unit = config["unit"]
    basis = "subunit_fraction"
    normalization = "all target subunits"
    states = tuple(
        AssemblyState(name, (("target", count),))
        for name, count in (("monomer", 1), ("tetramer", 4))
    )
    assembly_context = AssemblyDistributionContext(
        "analytic target", states, config["conditions"], basis, normalization
    )
    function_context = AssemblyFunctionalContext(
        "analytic target",
        config["conditions"],
        "additive rate per subunit",
        unit,
        basis,
        normalization,
    )
    activity = dict(config["activity_by_state"])
    model = AssemblyActivityModel(
        function_context,
        tuple(
            (
                state,
                FunctionalReadout(
                    activity[state.assembly_id],
                    unit,
                    "analytic state activity",
                    (activity[state.assembly_id], activity[state.assembly_id]),
                ),
            )
            for state in states
        ),
    )
    width = _fraction(config["fraction_half_width"])
    ligand = ("analytic modulator at fixed level",)
    distributions = []
    for arm, exposures in (("reference", ()), ("treated", ligand)):
        tetramer = config["tetramer_fractions"][arm]
        fractions = tuple(
            AssemblyFraction(
                state.assembly_id,
                ThermodynamicQuantity(
                    value, "dimensionless", (value - width, value + width)
                ),
            )
            for state, value in zip(states, (1 - tetramer, tetramer), strict=True)
        )
        distributions.append(
            AssemblyDistribution(
                assembly_context, exposures, fractions, "analytic input"
            )
        )
    comparison = compare_assembly_distributions(*distributions)
    width = config["functional_half_width"]
    results = {}
    for name, treated in config["treated_activities"].items():
        reference = config["reference_activity"]
        contrast = AssemblyFunctionalContrast(
            function_context,
            (),
            ligand,
            FunctionalReadout(
                reference,
                unit,
                "analytic reference",
                (reference - width, reference + width),
            ),
            FunctionalReadout(
                treated, unit, "analytic treated", (treated - width, treated + width)
            ),
        )
        result = assess_assembly_function(
            comparison,
            observed=contrast,
            model=model,
            residual_margin=config["residual_margin"],
        )
        results[name] = asdict(result)
    return results


def run(protocol_path=_PROTOCOL):
    content = protocol_path.read_bytes()
    protocol = json.loads(content)
    return {
        "protocol_sha256": sha256(content).hexdigest(),
        "study": protocol["study"],
        "pkm2": _pkm2(protocol, protocol_path.parent),
        "analytic": _analytic(protocol["analytic_control"]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, help="Save the deterministic JSON report."
    )
    output = parser.parse_args().output
    report = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    if output is None:
        print(report, end="")
    else:
        output.write_text(report, encoding="utf-8")


if __name__ == "__main__":
    main()
