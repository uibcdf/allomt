"""Freeze GRB2 structural/sequence scores, then open abundance-controlled mutations."""

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from contextlib import nullcontext
from dataclasses import replace
from math import hypot, isfinite
from pathlib import Path
from statistics import fmean

from _conformer_sources import credit_software, pdb_source, verify_digest
from compare_pdz2_route_reporters import METHODS

import allomt

REFERENCE = "TYVQALFDFDPQEDGELGFRRGDFIHVMDNSDPNWWKGACHGQTGMFPRNYVTPVN"
DOI = "10.1038/s41586-022-04586-4"
DIGESTS = {
    "2vwf.pdb": "1c7a5060f91b00bdfd20fb79c395fcdf55a4b8b9bb507c331ab8575d19a7a508",
    "PF00018_seed.txt": "1009a01f6d66f74e25aebf4fadd28e185fc0c366c560c9cc4f050fafaafcded1",
    "PF00018_seed_chicken_human_align.fasta": "03931d8dcb0662b8fb977c4d6205240149c00b8de8eecce5b1c1d50e41e042a6",
    "model_data.txt": "c48ecb5880b3bd62d520939f76d3cac061a17a5fb00fd4bd9dba6d530caf747c",
}
EXCLUDED = {7, 46, 51, 54}
ANIMALS = {"HUMAN", "CHICK", "MOUSE", "BOVIN", "DROME", "CAEEL"}
FUNGI = {"YEAST", "SCHPO", "CANAL", "CANGA"}


def sequence_panels(directory):
    """Use the supplied seed mapping; do not infer a new alignment from outcomes."""
    for name in DIGESTS.keys() - {"model_data.txt", "2vwf.pdb"}:
        verify_digest(directory / name, DIGESTS[name])
    seed = [
        line.split()
        for line in (directory / "PF00018_seed.txt").read_text().splitlines()
    ]
    lines = (
        (directory / "PF00018_seed_chicken_human_align.fasta").read_text().splitlines()
    )
    if lines[0] != ">chicken" or lines[2] != ">human" or len(lines) != 4:
        raise ValueError("unexpected reference alignment")
    chicken, human = lines[1].replace(".", "-"), lines[3].replace(".", "-")
    if human.replace("-", "") != REFERENCE:
        raise ValueError("human alignment differs from the study reference")
    (template,) = [row for name, row in seed if name == "GRB2_CHICK/162-207"]
    if chicken[3:-7] != template.replace(".", "-"):
        raise ValueError("seed and supplied reference alignment do not share an axis")
    mapping, position = [], 0
    for aa in human:
        if aa != "-":
            position += 1
        mapping.append(
            None if aa == "-" else allomt.ResidueIdentity("A", str(position), aa)
        )
    panels = {}
    for label, taxa in (("animals", ANIMALS), ("fungi", FUNGI)):
        members = [
            (name, row.replace(".", "-"))
            for name, row in seed
            if name.split("/")[0].split("_")[-1] in taxa
        ]
        panels[label] = allomt.ProteinAlignment(
            "GRB2_HUMAN",
            ("GRB2_HUMAN", *(name for name, _ in members)),
            (human[3:-7], *(row for _, row in members)),
            tuple(mapping[3:-7]),
            f"Faure et al. supplied PF00018 seed, {label}; shared human mapping reference",
        )
    return panels


def predict(directory):
    import elastnetmt as enm
    import molsysmt as msm
    import networkx as nx
    import numpy as np
    from Bio.SeqUtils import seq1
    from evaluate_design_panel import _atom_labels
    from molsysmt import pyunitwizard as puw

    path = directory / "2vwf.pdb"
    verify_digest(path, DIGESTS[path.name])
    system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    fields, keys = _atom_labels(system)
    atom_by_position = {
        int(pos): i
        for i, (chain, pos, _) in enumerate(keys)
        if chain == "A"
        and pos.isdecimal()
        and 1 <= int(pos) <= 56
        and fields["atom_name"][i] == "CA"
    }
    if set(atom_by_position) != set(range(1, 57)):
        raise ValueError("expected 56 unique protein alpha carbons")
    for position, atom in atom_by_position.items():
        expected = "A" if position == 54 else REFERENCE[position - 1]
        if seq1(keys[atom][2]) != expected:
            raise ValueError(
                "structure mapping differs from the declared P54A template"
            )
    peptide = [
        i
        for i, key in enumerate(keys)
        if key[0] == "B"
        and fields["group_type"][i] == "amino acid"
        and fields["atom_type"][i] not in {"H", "D"}
    ]
    if not peptide:
        raise ValueError("missing peptide receiver")
    atoms = tuple(atom_by_position.values())
    distances = puw.get_value(
        msm.structure.get_distances(
            system, selection=atoms, selection_2=peptide, structure_indices=0, pbc=False
        ),
        to_unit="angstrom",
    )[0].min(axis=1)
    distance = dict(zip(atom_by_position, map(float, distances), strict=True))
    receiver = min(distance, key=lambda i: (distance[i], i))
    remote = max(
        (i for i in distance if i not in EXCLUDED), key=lambda i: (distance[i], -i)
    )
    (contacts,) = msm.structure.get_contacts(
        system,
        selection=peptide,
        selection_2='chain_id == "A" and group_type == "amino acid" and atom_type != "H"',
        structure_indices=0,
        threshold="5 angstrom",
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )
    touching = {int(keys[i][1]) for _, i in contacts}
    ref = allomt.ReceptorContext(
        f"2VWF sha256 {DIGESTS['2vwf.pdb']}",
        "GRB2 C-SH3 P54A template, chain A residues 1–56",
        fields["group_index"],
    )
    network = enm.GaussianNetworkModel(
        system,
        selection=f"atom_index in {list(atoms)}",
        cutoff="8 angstrom",
        pbc=False,
        engine="vectorized",
    )
    if tuple(network.atom_indices) != atoms:
        raise ValueError("GNM node axis mismatch")
    correlations = network.get_cross_correlations(n_modes=32)
    (pairs,) = msm.structure.get_contacts(
        system,
        selection=atoms,
        structure_indices=0,
        threshold="8 angstrom",
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )
    model = allomt.CommunicationModel(
        ref,
        atoms,
        tuple(map(tuple, pairs)),
        correlations,
        "ElastNetMT GNM, 32 modes, 8 angstrom contacts",
    )
    source, target = (atom_by_position[i] for i in (remote, receiver))
    settings = dict(
        reference=ref,
        source_atom=source,
        target_atom=target,
        graph_backend=nx,
        array_backend=np,
    )
    weighted = allomt.assess_communication_flow(model, **settings)
    unit = allomt.assess_communication_flow(
        replace(
            model,
            contacts=tuple(weighted.edge_currents),
            correlations=np.ones_like(correlations),
            provenance="unit weights on the same eligible contacts",
        ),
        **settings,
    )
    routes = allomt.compare_communication_routes(
        {"GRB2": model},
        reference=ref,
        site_id="most distant alpha carbon",
        site_atoms=(source,),
        functional_atoms=(target,),
        graph_backend=nx,
        max_paths=5,
    )
    if not weighted.connected or len(routes.routes) != 5:
        raise ValueError("expected connected five-route comparison")
    participation = Counter(a for route in routes.routes for a in route.atoms[1:-1])
    masks = {}
    for intervention in routes.perturbations:
        (outcome,) = intervention.outcomes
        masks[intervention.atom] = (
            None
            if outcome.after_cost is None
            else round(outcome.after_cost - outcome.before_cost, 12)
        )
    degree = Counter(a for edge in weighted.edge_currents for a in edge)
    sep = puw.get_value(
        msm.structure.get_distances(
            system,
            selection=atoms,
            selection_2=[source, target],
            structure_indices=0,
            pbc=False,
        ),
        to_unit="angstrom",
    )[0].sum(axis=1)
    proximity = dict(zip(atoms, map(float, sep), strict=True))
    eligible = sorted(set(atom_by_position) - touching - EXCLUDED - {remote, receiver})
    scores = {
        i: {
            "weighted_current": weighted.intermediate_currents[atom_by_position[i]],
            "unit_current": unit.intermediate_currents[atom_by_position[i]],
            "paths": participation[atom_by_position[i]],
            "mask": masks.get(atom_by_position[i], 0.0),
            "degree": degree[atom_by_position[i]],
            "proximity": -proximity[atom_by_position[i]],
        }
        for i in eligible
    }
    axis = {
        i: allomt.ResidueIdentity("A", str(i), aa) for i, aa in enumerate(REFERENCE, 1)
    }
    reports = {}
    for name, alignment in sequence_panels(directory).items():
        result = allomt.assess_site_coevolution(
            alignment,
            site=[axis[i] for i in eligible],
            functional=[
                axis[i] for i in sorted(touching & axis.keys()) if i not in EXCLUDED
            ],
        )
        supported = defaultdict(list)
        for pair in result.pairs:
            if pair.corrected_bits is not None:
                supported[int(pair.site.residue_id)].append(pair.corrected_bits)
        entropy = {
            int(c.residue.residue_id): c.entropy_bits
            for c in result.columns
            if c.residue is not None and c.entropy_bits is not None
        }
        reports[name] = {
            "sequence_ids": alignment.sequence_ids,
            "effective_sequences": result.effective_sequences,
            "complete_columns": sum(c.entropy_bits is not None for c in result.columns),
            "scores": {
                i: {
                    "covariation": max(v),
                    "conservation": -entropy[i],
                    "proximity": -distance[i],
                }
                for i, v in supported.items()
            },
            "credit_recorded": result.attribution["status"] == "recorded",
        }
    return {
        "schema": "allomt.grb2-forecast@1",
        "reference": REFERENCE,
        "digests": DIGESTS,
        "endpoints": [remote, receiver],
        "excluded_contacts": sorted(touching),
        "excluded_prior_exposure_or_template": sorted(EXCLUDED),
        "scores": scores,
        "panels": reports,
        "runtime": {
            "molsysmt": msm.__version__,
            "elastnetmt": enm.__version__,
            "networkx": nx.__version__,
        },
        "credit_recorded": [
            r.attribution["status"] == "recorded" for r in (weighted, unit, routes)
        ],
    }


def observed(directory):
    path = directory / "model_data.txt"
    verify_digest(path, DIGESTS[path.name])
    records = {"binding": {}, "abundance": {}}
    controls = {"binding": set(), "abundance": set()}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["Nham_aa"] not in {"0", "1"}:
                continue
            if (row["dataset_binding"], row["dataset_folding"]) not in {
                ("1", "0"),
                ("0", "1"),
            }:
                raise ValueError("ambiguous assay membership")
            label = "binding" if row["dataset_binding"] == "1" else "abundance"
            if row["Nham_aa"] == "0":
                if row["aa_seq"] != REFERENCE + "*":
                    raise ValueError("WT reference differs")
                controls[label].add(tuple(float(row[k]) for k in ("fitness", "SE")))
                continue  # The authors duplicated WT for model fitting; not independent data.
            match = re.fullmatch(r"([A-Z])(\d+)([A-Z])", row["id"])
            if match is None:
                raise ValueError("unexpected single-substitution identity")
            old, position, new = match.groups()
            position = int(position)
            if (
                not 1 <= position <= len(REFERENCE)
                or REFERENCE[position - 1] != old
                or new == old
                or new not in set("ACDEFGHIKLMNPQRSTVWY")
            ):
                raise ValueError("mutation does not match the reference")
            altered = REFERENCE[: position - 1] + new + REFERENCE[position:]
            if row["aa_seq"] != altered + "*":
                raise ValueError("mutant sequence does not match its identity")
            values = tuple(float(row[k]) for k in ("fitness", "SE"))
            if not all(map(isfinite, values)) or values[1] < 0:
                continue
            key = (position, old, new)
            if key in records[label]:
                raise ValueError("repeated measured substitution")
            records[label][key] = values
    if any(len(rows) != 1 for rows in controls.values()):
        raise ValueError("expected one unique WT estimate per assay")
    binding_wt, abundance_wt = (
        next(iter(controls[name])) for name in ("binding", "abundance")
    )
    if (
        not all(isfinite(v) for row in (binding_wt, abundance_wt) for v in row)
        or min(binding_wt[1], abundance_wt[1]) < 0
    ):
        raise ValueError("invalid WT calibration")
    losses = defaultdict(list)
    for key, (value, _) in records["binding"].items():
        control = records["abundance"].get(key)
        if (
            control is not None
            and control[0] - abundance_wt[0] - 1.96 * hypot(control[1], abundance_wt[1])
            >= -0.25
        ):
            losses[key[0]].append(binding_wt[0] - value)
    return {
        i: {"loss": fmean(values), "substitutions": len(values)}
        for i, values in losses.items()
    }


def evaluate(forecast, directory):
    from scipy.stats import spearmanr

    if (
        forecast["schema"] != "allomt.grb2-forecast@1"
        or forecast["digests"] != DIGESTS
        or forecast["reference"] != REFERENCE
    ):
        raise ValueError("forecast belongs to a different protocol or input")
    outcomes = observed(directory)

    def comparison(scores, methods, positions):
        results = {}
        for method in methods:
            ranked = sorted(positions, key=lambda i: (-scores[i][method], i))
            prediction = [scores[i][method] for i in positions]
            values = [outcomes[i]["loss"] for i in positions]
            rho = (
                None
                if len(positions) < 3 or min(len(set(prediction)), len(set(values))) < 2
                else float(spearmanr(prediction, values).statistic)
            )
            top = ranked[:5]
            results[method] = {
                "spearman": rho,
                "distinct_scores": len(set(prediction)),
                "cutoff_tie": len(ranked) > 5
                and scores[ranked[4]][method] == scores[ranked[5]][method],
                "top_positions": top,
                "top_mean_loss": fmean(outcomes[i]["loss"] for i in top)
                if top
                else None,
            }
        return {
            "positions": positions,
            "substitutions": sum(outcomes[i]["substitutions"] for i in positions),
            "methods": results,
        }

    scores = {int(i): v for i, v in forecast["scores"].items()}
    eligible = sorted(
        i
        for i in scores.keys() & outcomes.keys()
        if all(scores[i][k] is not None for k in METHODS)
    )
    panels = {
        name: {int(i): row for i, row in data["scores"].items()}
        for name, data in forecast["panels"].items()
    }
    common = sorted(
        set(eligible).intersection(*(set(panel) for panel in panels.values()))
    )
    return {
        "abundance_filter": "fitness - WT - 1.96 hypot(SE, WT_SE) >= -0.25 native fitness units; zero assay covariance assumed",
        "routes": comparison(scores, METHODS, eligible),
        "sequence_panels": {
            name: comparison(
                panel, ("covariation", "conservation", "proximity"), common
            )
            for name, panel in panels.items()
        },
        "position_outcomes": {i: outcomes[i] for i in eligible},
        "interpretation": "binding fitness with an abundance screen; no direct proof of path causality or unchanged stability",
    }


def cite(ackredit, mode):
    """Credit observations alone, structural prediction or executed rank scoring."""
    if mode not in {"predict", "evaluate", "observations"}:
        raise ValueError("unknown GRB2 credit mode")
    ackredit.register_item(
        id=f"doi:{DOI}",
        doi=DOI,
        type="article",
        title="Mapping the energetic and allosteric landscapes of protein binding domains",
        authors=[
            "Faure, Andre J.",
            "Domingo, Júlia",
            "Schmiedel, Jörn M.",
            "Hidalgo-Carcedo, Cristina",
            "Diss, Guillaume",
            "Lehner, Ben",
        ],
        year=2022,
    )
    ackredit.track_item(
        f"doi:{DOI}",
        roles=["data_source"],
        context={
            "input": "supplied structure and seed alignment"
            if mode == "predict"
            else "measured BindingPCA and AbundancePCA fitness; no MoCHI fit executed"
        },
    )
    if mode == "predict":
        import Bio
        import elastnetmt
        import molsysmt
        from molsysmt import pyunitwizard

        # Source metadata are also retained in the author's unmodified PDB header.
        source = pdb_source(
            "2VWF",
            "GRB2 SH3C (2)",
            2009,
            [
                "Harkiolaki, M.",
                "Tsirka, T.",
                "Feller, S. M.",
            ],
        )
        ackredit.register_item(**source)
        ackredit.track_item(source["id"], roles=["data_source"])
        software_id = f"software:elastnetmt:{elastnetmt.__version__}"
        ackredit.register_item(
            id=software_id,
            type="software",
            title="ElastNetMT",
            version=elastnetmt.__version__,
            url="https://github.com/uibcdf/elastnetmt",
        )
        ackredit.track_item(
            software_id,
            roles=["executed_software"],
            context={"use": "GNM cross correlations"},
        )
        for name, module in (
            ("molsysmt", molsysmt),
            ("pyunitwizard", pyunitwizard),
            ("biopython", Bio),
        ):
            credit_software(
                ackredit, name, module.__version__, "GRB2 structure and residue mapping"
            )
    elif mode == "evaluate":
        import scipy
        from compare_gck_covariation import cite as cite_gck

        cite_gck(ackredit, "association")
        credit_software(
            ackredit,
            "scipy",
            scipy.__version__,
            "rank association with measured mutation effects",
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("predict", "evaluate"))
    parser.add_argument("data", type=Path)
    parser.add_argument("--forecast", type=Path)
    parser.add_argument("--bibtex", type=Path, required=True)
    args = parser.parse_args()
    if args.mode == "evaluate" and args.forecast is None:
        parser.error("evaluation requires the frozen --forecast")
    import ackredit

    mechanical_credit = nullcontext()
    if args.mode == "predict":
        import elastnetmt

        mechanical_credit = elastnetmt.attribution()
    with ackredit.session(f"GRB2 {args.mode}"), allomt.attribution(), mechanical_credit:
        result = (
            predict(args.data)
            if args.mode == "predict"
            else evaluate(json.loads(args.forecast.read_text()), args.data)
        )
        cite(ackredit, args.mode)
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
