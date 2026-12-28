"""Replay observed LacI rescue and epistasis on a common reporter scale."""

import argparse
import json
from collections import Counter
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path

from allomt import (
    FunctionalAssay,
    FunctionalReadout,
    FunctionalVariant,
    ResidueIdentity,
    ResidueSubstitution,
    assess_functional_modulation,
    assess_mutation_rescue,
)

_PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/laci_mutation_rescue_protocol.json"
)


def _variant(protocol, construct, concentration, *, omit_combined):
    study = protocol["study"]
    unit = study["readout_unit"]

    def observation(dose):
        row = protocol["observations"][f"{construct}/{dose}"]
        mean, sem = row["mean"], row["sem"]
        return FunctionalReadout(
            mean,
            unit,
            f"{study['doi']} | {construct} | {dose} {study['concentration_unit']} IPTG"
            f" | mean ± SEM (n={row['count']})",
            (mean - sem, mean + sem),
        )

    assay = FunctionalAssay(
        construct,
        study["endpoint"],
        study["probe"],
        f"IPTG at {concentration} {study['concentration_unit']}",
        study["conditions"],
        unit,
    )
    functional = assess_functional_modulation(
        assay,
        basal=None,
        probe_only=observation(0),
        intervention_only=None,
        combined=None if omit_combined else observation(concentration),
        neutral_margin=0.0,
    )
    reference = study["reference"]
    substitutions = (
        ()
        if construct == reference
        else tuple(
            ResidueSubstitution(ResidueIdentity("", name[1:-1], name[0]), name[-1])
            for name in construct.split("-")
        )
    )
    return FunctionalVariant(reference, functional, substitutions)


def _case(protocol, affected, suppressor, concentration, *, omit=None):
    constructs = {
        "reference": protocol["study"]["reference"],
        "affected": affected,
        "suppressor": suppressor,
        "double": f"{affected}-{suppressor}",
    }
    variants = {
        role: _variant(protocol, construct, concentration, omit_combined=omit == role)
        for role, construct in constructs.items()
    }
    result = assess_mutation_rescue(**variants, **protocol["decision"])
    contrasts = {}
    for name in (
        "affected_vs_reference",
        "double_vs_reference",
        "improvement",
        "epistasis",
        "probe_only_change",
    ):
        contrast = getattr(result, name)
        contrasts[name] = None if contrast is None else asdict(contrast)
    return {
        "constructs": constructs,
        "concentration": concentration,
        "omitted_combined_readout": omit,
        "status": result.status,
        "probe_only_requirement": result.probe_only_requirement,
        "attribution": result.attribution,
        **contrasts,
    }


def run(protocol_path=_PROTOCOL):
    content = protocol_path.read_bytes()
    protocol = json.loads(content)
    cases = [
        _case(protocol, affected, suppressor, concentration)
        for concentration in protocol["concentrations"]
        for affected in protocol["affected"]
        for suppressor in protocol["suppressors"]
    ]
    controls = {}
    for definition in protocol["controls"]:
        settings = dict(definition)
        control_id = settings.pop("id")
        controls[control_id] = _case(protocol, **settings)
    return {
        "protocol_sha256": sha256(content).hexdigest(),
        "study": protocol["study"],
        "decision": protocol["decision"],
        "status_counts": dict(Counter(case["status"] for case in cases)),
        "cases": cases,
        "controls": controls,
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
