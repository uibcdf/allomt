"""Compare fixed GCK covariation, conservation and proximity on reserved positions."""

import argparse
import csv
import json
from collections import defaultdict
from math import isfinite
from pathlib import Path
from statistics import fmean

from _conformer_sources import credit_software, verify_digest

import allomt

SYMBOLS = frozenset("ACDEFGHIKLMNPQRSTVWY")
REFERENCE = "P35557"
SEQUENCES = {
    "mammals": (
        "gck-40674.tsv",
        "66cc8b5984f534ffe2ffa4f36f1fc96dde52717b0f2c3e60d6dc6e942cf75087",
    ),
    "ray-finned fish": (
        "gck-7898.tsv",
        "9472ec6131b702978f3fe1a21eedb0e38115cf8fbbedfbc9d822d44a0892f391",
    ),
}
MEASUREMENTS = {
    "activity": (
        "gck-activity.csv",
        "f7efb1d51dd380fcd275c56da70592634b945579bbdf3acc065ffe226c19e7cd",
    ),
    "abundance": (
        "gck-abundance.csv",
        "75fdeece9cc1c1a35a417956b1e9d5c62c39fe0a4a7c91a364bc43111c837dc7",
    ),
}
STRUCTURE_SHA256 = "adaa363e69977f32d074bcb6d334fd0ebab9d5e5504f1cf47b41c51ecb860d1a"
MIN_ABUNDANCE = 0.75
REFERENCES = {
    "sequences": (
        "10.1093/nar/gkae1010",
        "UniProt: the Universal Protein Knowledgebase in 2025",
        ["The UniProt Consortium"],
        2025,
    ),
    "alignment": (
        "10.1016/0022-2836(82)90398-9",
        "An improved algorithm for matching biological sequences",
        ["Gotoh, Osamu"],
        1982,
    ),
    "matrix": (
        "10.1073/pnas.89.22.10915",
        "Amino acid substitution matrices from protein blocks",
        ["Henikoff, Steven", "Henikoff, Jorja G."],
        1992,
    ),
    "activity": (
        "10.1186/s13059-023-02935-8",
        "A comprehensive map of human glucokinase variant activity",
        [
            "Gersing, Sarah K.",
            "Cagiada, Matteo",
            "Gebbia, Marinella",
            "Gjesing, Anette P.",
            "Coté, A. G.",
            "Seesankar, G.",
            "Li, R.",
            "Tabet, Daniel",
            "Weile, Jochen",
            "Stein, Amelie",
            "Gloyn, Anna L.",
            "Hansen, Torben",
            "Roth, Frederick P.",
            "Lindorff-Larsen, Kresten",
            "Hartmann-Petersen, Rasmus",
        ],
        2023,
    ),
    "abundance": (
        "10.1186/s13059-024-03238-2",
        "Characterizing glucokinase variant mechanisms using a multiplexed abundance assay",
        [
            "Gersing, Sarah K.",
            "Schulze, Thea K.",
            "Cagiada, Matteo",
            "Stein, Amelie",
            "Roth, Frederick P.",
            "Lindorff-Larsen, Kresten",
            "Hartmann-Petersen, Rasmus",
        ],
        2024,
    ),
    "association": (
        "10.2307/1412159",
        "The Proof and Measurement of Association between Two Things",
        ["Spearman, Charles"],
        1904,
    ),
}


def read_sequence_sets(directory):
    sets = {}
    for group, (file, digest) in SEQUENCES.items():
        path = directory / file
        verify_digest(path, digest)
        with path.open(newline="") as stream:
            sets[group] = list(csv.DictReader(stream, delimiter="\t"))
    return sets


def project(aligner, reference, query):
    alignment = aligner.align(reference, query)[0]
    row = ["-"] * len(reference)
    for (left, right), (start, stop) in zip(*alignment.aligned, strict=True):
        row[left:right] = query[start:stop]
    return "".join(row)


def alignment_rows(reference, candidates):
    from Bio.Align import PairwiseAligner, substitution_matrices

    aligner = PairwiseAligner(
        mode="global",
        substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10,
        extend_gap_score=-0.5,
    )
    ids, sequences = [REFERENCE], [reference]
    seen = {"9606"}
    for item in sorted(
        candidates, key=lambda x: (x["Reviewed"] != "reviewed", x["Entry"])
    ):
        accession, query, species = (
            item[k] for k in ("Entry", "Sequence", "Organism (ID)")
        )
        if species in seen or not set(query) <= SYMBOLS:
            continue
        row = project(aligner, reference, query)
        if row.count("-") > 23 or sum(
            a == b for a, b in zip(reference, row, strict=True)
        ) < 0.6 * len(reference):
            continue
        seen.add(species)
        ids.append(accession)
        sequences.append(row)
        if len(ids) == 64:
            break
    if len(ids) < 8:
        raise ValueError(
            "too few mapped ortholog candidates for the predefined comparison"
        )
    return tuple(ids), tuple(sequences), aligner.algorithm


def structural_context(path, reference):
    import molsysmt as msm
    from Bio.SeqUtils import seq1
    from evaluate_design_panel import _atom_labels, _reference_groups
    from molsysmt import pyunitwizard as puw

    system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    fields, keys = _atom_labels(system)
    glucose = _reference_groups(system, fields, keys, "GLC", ["A"], 4.0, "A")
    local = _reference_groups(system, fields, keys, "GLC", ["A"], 5.0, "A")
    mapped = {}
    for atom, key in enumerate(keys):
        chain, pos, name = key
        if chain != "A" or not pos.isdecimal() or fields["atom_name"][atom] != "CA":
            continue
        i = int(pos)
        if 1 <= i <= len(reference) and seq1(name) == reference[i - 1]:
            if i in mapped:
                raise ValueError(f"repeated alpha carbon at GCK position {i}")
            mapped[i] = (atom, key)
    functional = sorted(int(pos) for _, pos, _ in glucose)
    if not functional or any(i not in mapped for i in functional):
        raise ValueError("no verified correspondence to the glucose receiver")
    positions = sorted(
        i for i, (_, key) in mapped.items() if i % 5 == 0 and key not in local
    )
    distances = msm.structure.get_distances(
        system,
        selection=[mapped[i][0] for i in positions],
        selection_2=[mapped[i][0] for i in functional],
        structure_indices=0,
        pbc=False,
    )
    nearest = puw.get_value(distances, to_unit="angstrom")[0].min(axis=1)
    return (
        positions,
        functional,
        dict(zip(positions, map(float, nearest), strict=True)),
        msm.__version__,
    )


def forecast(directory, path):
    verify_digest(path, STRUCTURE_SHA256)
    sequence_sets = read_sequence_sets(directory)
    (reference,) = (
        r["Sequence"] for r in sequence_sets["mammals"] if r["Entry"] == REFERENCE
    )
    if len(reference) != 465 or not set(reference) <= SYMBOLS:
        raise ValueError("unexpected human glucokinase sequence")
    positions, functional, distances, msm_version = structural_context(path, reference)
    axis = tuple(
        allomt.ResidueIdentity("A", str(i), aa) for i, aa in enumerate(reference, 1)
    )
    reports = {}
    for group, candidates in sequence_sets.items():
        ids, rows, algorithm = alignment_rows(reference, candidates)
        result = allomt.assess_site_coevolution(
            allomt.ProteinAlignment(REFERENCE, ids, rows, axis, f"UniProt {group} GCK"),
            site=[axis[i - 1] for i in positions],
            functional=[axis[i - 1] for i in functional],
        )
        supported = defaultdict(list)
        for row in result.pairs:
            if row.corrected_bits is not None:
                supported[int(row.site.residue_id)].append(row.corrected_bits)
        reports[group] = {
            "aligned_accessions": ids,
            "alignment_algorithm": algorithm,
            "effective_sequences": result.effective_sequences,
            "complete_columns": sum(
                column.entropy_bits is not None for column in result.columns
            ),
            "predictions": {
                i: {
                    "covariation": max(supported[i]),
                    "conservation": -result.columns[i - 1].entropy_bits,
                    "proximity": -distances[i],
                    "scored_pairs": len(supported[i]),
                }
                for i in positions
                if supported[i]
            },
            "credit_recorded": result.attribution["status"] == "recorded",
        }
    return {
        "structure_digest": STRUCTURE_SHA256,
        "molsysmt": msm_version,
        "receiver_positions": functional,
        "structurally_eligible": positions,
        "reference": reference,
        "clades": reports,
    }


def observed_losses(directory, reference):
    variants = {}
    for field, (file, digest) in MEASUREMENTS.items():
        path = directory / file
        verify_digest(path, digest)
        variants[field] = {}
        with path.open(newline="") as stream:
            for row in csv.DictReader(stream):
                original, altered = row["aa_ref"], row["aa_var"]
                score = row[f"{field}_score"]
                if (
                    len(original) != 1
                    or len(altered) != 1
                    or altered not in SYMBOLS
                    or altered == original
                    or not score
                ):
                    continue
                position = int(float(row["residue_number"]))
                if (
                    not 1 <= position <= len(reference)
                    or reference[position - 1] != original
                ):
                    raise ValueError(
                        "DMS substitution disagrees with the reference sequence"
                    )
                key = (position, original, altered)
                if key in variants[field]:
                    raise ValueError(f"repeated substitution {key} in {field}")
                numeric = float(score)
                if isfinite(numeric):
                    variants[field][key] = numeric
    losses = defaultdict(list)
    for key, activity in variants["activity"].items():
        abundance = variants["abundance"].get(key)
        if abundance is not None and abundance >= MIN_ABUNDANCE:
            losses[key[0]].append(1 - activity)
    return {i: (fmean(group), len(group)) for i, group in losses.items()}


def score(report, directory):
    from scipy.stats import spearmanr

    def correlation(predicted, measured):
        if len(predicted) < 3 or min(len(set(predicted)), len(set(measured))) < 2:
            return None
        return float(spearmanr(predicted, measured).statistic)

    outcomes = observed_losses(directory, report["reference"])
    clades = {
        group: {int(i): r for i, r in data["predictions"].items()}
        for group, data in report["clades"].items()
    }
    common = sorted(set(outcomes).intersection(*clades.values()))
    results = {}
    for group, predictions in clades.items():
        positions = sorted(outcomes.keys() & predictions.keys())
        results[group] = {
            label: {
                "positions": len(sites),
                "substitutions": sum(outcomes[i][1] for i in sites),
                "spearman": {
                    method: correlation(
                        [predictions[i][method] for i in sites],
                        [outcomes[i][0] for i in sites],
                    )
                    for method in ("covariation", "conservation", "proximity")
                },
            }
            for label, sites in (("within_clade", positions), ("common", common))
        }
    return results


def cite(ackredit, *uses):
    for use in uses:
        doi, title, authors, year = REFERENCES[use]
        key = f"doi:{doi}"
        ackredit.register_item(
            id=key, doi=doi, title=title, authors=authors, year=year, type="article"
        )
        role = (
            "data_source"
            if use in {"sequences", "activity", "abundance"}
            else "scientific_criterion"
        )
        ackredit.track_item(key, roles=[role], context={"use": use})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("pdb", type=Path)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--bibtex", type=Path)
    args = parser.parse_args()
    if args.bibtex:
        import ackredit
        import Bio

        with ackredit.session("GCK coevolution and activity"), allomt.attribution():
            report = forecast(args.data, args.pdb)
            if not all(clade["credit_recorded"] for clade in report["clades"].values()):
                raise RuntimeError("missing sequence-covariation credit")
            cite(ackredit, "sequences", "alignment", "matrix")
            credit_software(
                ackredit,
                "Biopython",
                Bio.__version__,
                "align GCK orthologs onto the human reference",
            )
            credit_software(
                ackredit,
                "MolSysMT",
                report["molsysmt"],
                "GCK glucose contacts and distances",
            )
            pdb = {
                "id": "doi:10.2210/pdb1v4s/pdb",
                "doi": "10.2210/pdb1v4s/pdb",
                "type": "dataset",
                "title": "Crystal structure of human glucokinase",
                "year": 2004,
            }
            ackredit.register_item(**pdb)
            ackredit.track_item(
                pdb["id"], roles=["data_source"], context={"sha256": STRUCTURE_SHA256}
            )
            if args.score:
                report["evaluation"] = score(report, args.data)
                cite(ackredit, "activity", "abundance")
                if any(
                    value is not None
                    for by_scope in report["evaluation"].values()
                    for outcome in by_scope.values()
                    for value in outcome["spearman"].values()
                ):
                    import scipy

                    cite(ackredit, "association")
                    credit_software(
                        ackredit,
                        "SciPy",
                        scipy.__version__,
                        "Spearman correlation on matched reserved positions",
                    )
            args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    else:
        report = forecast(args.data, args.pdb)
        if args.score:
            report["evaluation"] = score(report, args.data)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
