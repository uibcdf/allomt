"""Replay observed GRB2 double-mutant cycles without fabricated assay arms."""

import argparse
import csv
import json
from collections import Counter
from dataclasses import asdict
from math import hypot, isfinite
from pathlib import Path
from statistics import median

from _conformer_sources import verify_digest
from compare_grb2_interventions import (
    ANIMALS,
    DIGESTS,
    DOI,
    FUNGI,
    REFERENCE,
    cite,
    sequence_panels,
)

import allomt as allo


def read_observations(directory):
    path = directory / "model_data.txt"
    verify_digest(path, DIGESTS[path.name])
    records = {"binding": {}, "abundance": {}}
    counts = Counter()
    amino = set("ACDEFGHIKLMNPQRSTVWY")
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["Nham_aa"] not in {"0", "1", "2"}:
                continue
            sequence = row["aa_seq"]
            if len(sequence) != len(REFERENCE) + 1 or sequence[-1] != "*":
                raise ValueError("unexpected GRB2 sequence length or terminal stop")
            if set(sequence[:-1]) - amino:
                counts["noncanonical_excluded"] += 1
                continue
            substitutions = tuple(
                (i + 1, a, b)
                for i, (a, b) in enumerate(zip(REFERENCE, sequence[:-1], strict=True))
                if a != b
            )
            if len(substitutions) != int(row["Nham_aa"]):
                raise ValueError("sequence and substitution count disagree")
            flags = row["dataset_binding"], row["dataset_folding"]
            if flags not in {("1", "0"), ("0", "1")}:
                raise ValueError("ambiguous assay membership")
            assay = "binding" if flags[0] == "1" else "abundance"
            values = tuple(float(row[key]) for key in ("fitness", "SE"))
            if not all(map(isfinite, values)) or values[1] < 0:
                counts["nonfinite_excluded"] += 1
                continue
            if substitutions in records[assay]:
                if records[assay][substitutions] != values:
                    raise ValueError("conflicting repeated observation")
                counts[f"{assay}_identical_duplicates"] += 1
            records[assay][substitutions] = values
    if any(() not in records[assay] for assay in records):
        raise ValueError("missing measured WT")
    return records, dict(counts)


def variant(assay, key, values):
    substitutions = tuple(
        allo.ResidueSubstitution(allo.ResidueIdentity("A", str(i), old), new)
        for i, old, new in key
    )
    name = "GRB2 WT" if not key else ":".join(f"{a}{i}{b}" for i, a, b in key)
    context = allo.FunctionalAssay(
        name,
        f"{assay} fitness",
        "GAB2 peptide" if assay == "binding" else "abundance reporter",
        "published PCA assay",
        "Faure et al. GRB2 SH3C; within-assay context",
        "fitness",
    )
    value, se = values
    measured = allo.FunctionalReadout(
        value,
        "fitness",
        f"doi:{DOI}; measured {assay}, {name}",
        (value - 1.96 * se, value + 1.96 * se),
    )
    modulation = allo.assess_functional_modulation(
        context,
        basal=None,
        probe_only=measured,
        intervention_only=None,
        combined=None,
        neutral_margin=0.1,
    )
    return allo.FunctionalVariant("GRB2 WT", modulation, substitutions)


def summarize(rows):
    values = [row["epistasis"] for row in rows]
    return {
        "cycles": len(rows),
        "median_epistasis": median(values) if values else None,
        "range": (min(values), max(values)) if values else None,
        "directions": dict(Counter(row["direction"] for row in rows)),
    }


def mutation_cycles(records):
    output, first_cycle = {}, None
    abundance = records["abundance"]
    wt, wt_se = abundance[()]
    for label, data in records.items():
        variants = {key: variant(label, key, values) for key, values in data.items()}
        rows, missing = [], 0
        for key in sorted(k for k in data if len(k) == 2):
            singles = (key[:1], key[1:])
            if any(k not in data for k in singles):
                missing += 1
                continue
            cycle = tuple(variants[k] for k in ((), *singles, key))
            if first_cycle is None:
                first_cycle = cycle
            result = allo.assess_mutation_epistasis(
                *cycle, neutral_margin=0.1, response="probe_only"
            )
            controlled = all(
                k in abundance
                and abundance[k][0] - wt - 1.96 * hypot(abundance[k][1], wt_se) >= -0.25
                for k in (*singles, key)
            )
            rows.append(
                {
                    "substitutions": key,
                    "epistasis": result.epistasis.value,
                    "bounds": result.epistasis.bounds,
                    "direction": result.epistasis_direction,
                    "abundance_preserved": controlled,
                }
            )
        output[label] = {
            "summary": summarize(rows),
            "abundance_preserved": summarize(
                [r for r in rows if r["abundance_preserved"]]
            ),
            "missing_single_cycles": missing,
            "rows": rows,
        }
    return output, first_cycle


def sequence_control(directory):
    panels = sequence_panels(directory)
    template = panels["animals"]
    seed = [
        line.split()
        for line in (directory / "PF00018_seed.txt").read_text().splitlines()
    ]
    rows = [
        ("GRB2_HUMAN", template.sequences[0]),
        *((name, row.replace(".", "-")) for name, row in seed),
    ]
    labels = []
    for name, _ in rows:
        species = name.split("/")[0].split("_")[-1]
        if species in ANIMALS:
            labels.append("animals")
        elif species in FUNGI:
            labels.append("fungi")
        elif species == "DICDI":
            labels.append("amoebozoa")
        else:
            raise ValueError(f"unregistered species suffix: {species}")
    alignment = allo.ProteinAlignment(
        "GRB2_HUMAN",
        tuple(name for name, _ in rows),
        tuple(row for _, row in rows),
        template.residues,
        "published PF00018 seed with supplied human reference mapping",
    )
    return alignment, labels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bibtex", type=Path, required=True)
    args = parser.parse_args()
    import ackredit

    records, duplicates = read_observations(args.inputs)
    cycles, first = mutation_cycles(records)
    with ackredit.session("GRB2 observed cycles"), allo.attribution():
        cite(ackredit, "observations")
        credited = allo.assess_mutation_epistasis(
            *first, neutral_margin=0.1, response="probe_only"
        )
        alignment, labels = sequence_control(args.inputs)
        mapped = [r for r in alignment.residues if r is not None]
        # All mapped pairs, with no selection based on the mutation outcomes.
        pairs = []
        for i, site in enumerate(mapped[:-1]):
            result = allo.assess_lineage_covariation(
                alignment,
                site=(site,),
                functional=mapped[i + 1 :],
                lineages=labels,
                provenance="prespecified broad species suffix groups",
                reweight=True,
            )
            pairs.extend(asdict(row) for row in result.pairs)
        report = {
            "protocol_issue": "MolI/allomt#94, comment 23530",
            "source": DIGESTS["model_data.txt"],
            "duplicate_handling": duplicates,
            "cycles": cycles,
            "lineage": {"support": result.lineage_support, "pairs": pairs},
            "method_recorded": credited.attribution["status"] == "recorded",
        }
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(
        json.dumps(
            {
                label: {key: value for key, value in rows.items() if key != "rows"}
                for label, rows in cycles.items()
            }
        )
    )


if __name__ == "__main__":
    main()
