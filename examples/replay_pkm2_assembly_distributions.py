"""Replay the PKM2 assembly signal from Figure 4B of Macpherson et al."""

import argparse
import json
from dataclasses import asdict, replace
from hashlib import sha256
from pathlib import Path

from allomt import (
    AssemblyDistribution,
    AssemblyDistributionContext,
    AssemblyFraction,
    AssemblyState,
    ThermodynamicQuantity,
    compare_assembly_distributions,
    compare_assembly_responses,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/pkm2_assembly_distributions_protocol.json"
)


def _fraction(record):
    if record["unit"] != "dimensionless":
        raise ValueError(
            "figure-reading bounds and margins require dimensionless fractions"
        )
    return record["value"]


def _labels(exposures):
    labels = {}
    for identifier, exposure in exposures.items():
        amount = exposure["concentration"]
        if amount["unit"] != "micromolar":
            raise ValueError("the pinned concentrations are reported in micromolar")
        labels[identifier] = f"{exposure['compound']} at {amount['value']} micromolar"
    return labels


def _distribution(context, bar, labels, error, provenance):
    boundaries = bar["boundaries_px"]
    height = boundaries[0] - boundaries[-1]
    fractions = []
    for state, bottom, top in zip(
        context.states, boundaries[:-1], boundaries[1:], strict=True
    ):
        value = (bottom - top) / height
        bounds = (max(0, value - error), min(1, value + error))
        fractions.append(
            AssemblyFraction(
                state.assembly_id, ThermodynamicQuantity(value, "dimensionless", bounds)
            )
        )
    return AssemblyDistribution(
        context,
        tuple(labels[key] for key in bar["exposures"]),
        tuple(fractions),
        provenance,
    )


def _read_distributions(protocol):
    study = protocol["study"]
    amount = study["protein_concentration"]
    if amount["unit"] != "micromolar":
        raise ValueError("the pinned protein concentration is reported in micromolar")
    context = AssemblyDistributionContext(
        "human PKM2",
        tuple(
            AssemblyState(state, (("PKM2", count),))
            for state, count in protocol["states"].items()
        ),
        f"{study['conditions']}; {amount['value']} micromolar PKM2",
        study["basis"],
        study["normalization"],
    )
    labels = _labels(protocol["exposures"])
    error = _fraction(protocol["digitization"]["half_width_fraction"])
    return {
        key: _distribution(
            context,
            bar,
            labels,
            error,
            f"{study['figure_doi']} | {key} | digitized bar",
        )
        for key, bar in protocol["bars"].items()
    }


def run(protocol_path=_PROTOCOL):
    content = protocol_path.read_bytes()
    protocol = json.loads(content)
    rows = _read_distributions(protocol)
    margin = _fraction(protocol["margin"])
    pairs = {
        key: asdict(
            compare_assembly_distributions(
                rows[before], rows[after], neutral_margin=margin
            )
        )
        for key, (before, after) in protocol["comparisons"].items()
    }
    responses = {
        key: asdict(
            compare_assembly_responses(
                *(rows[bar] for bar in bars),
                response_margin=margin,
                neutral_margin=margin,
            )
        )
        for key, bars in protocol["conditional_responses"].items()
    }
    control = protocol["missing_control"]
    reference = rows[control["reference"]]
    partial = replace(
        reference,
        fractions=tuple(
            row
            for row in reference.fractions
            if row.assembly_id != control["omit_reference"]
        ),
    )
    missing = compare_assembly_distributions(
        partial, rows[control["treated"]], neutral_margin=margin
    )
    return {
        "protocol_sha256": sha256(content).hexdigest(),
        "study": protocol["study"],
        "pairs": pairs,
        "responses": responses,
        "missing_control": {
            "missing_assemblies": partial.missing_assemblies,
            "unreported_fraction": partial.unreported_fraction,
            "comparison": asdict(missing),
        },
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
