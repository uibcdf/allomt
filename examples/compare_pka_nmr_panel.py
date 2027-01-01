"""Receive the pinned PKA deposit using the frozen AlloMT #96 protocol."""

import argparse
import json
import re
from dataclasses import asdict
from pathlib import Path

from _conformer_sources import verify_digest

import allomt as allo

MANIFEST = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/nmr_functional_validation/pka-inputs.json"
)
CONDITIONS = ("apo", "ADP", "ATPgammaN", "ATPgammaN_PKI5-24")
DATA = {
    "id": "doi:10.13020/7db9-vd97",
    "type": "dataset",
    "doi": "10.13020/7DB9-VD97",
    "title": "Proton and amide chemical shift list files of wild-type cAMP-dependent protein kinase a (PKA-C) and the chimeric mutant (PKA-JC) and MATLab scripts for the chemical shift analysis",
    "year": 2020,
    "authors": [
        "Veglia, Gianluigi",
        "Olivieri, Cristina",
        "Walker, Caitlin",
        "Veliparambil Subrahmanian, Manu",
    ],
}
PAPER = {
    "id": "doi:10.1038/s42003-021-01819-6",
    "type": "article",
    "doi": "10.1038/s42003-021-01819-6",
    "title": "Defective internal allosteric network imparts dysfunctional ATP/substrate-binding cooperativity in oncogenic chimera of protein kinase A",
    "year": 2021,
    "journal": "Communications Biology",
    "volume": "4",
    "pages": "321",
    "authors": [
        "Olivieri, Cristina",
        "Walker, Caitlin",
        "Karamafrooz, Adak",
        "Wang, Yingjie",
        "Manu, V. S.",
        "Porcelli, Fernando",
        "Blumenthal, Donald K.",
        "Thomas, David D.",
        "Bernlohr, David A.",
        "Simon, Sanford M.",
        "Taylor, Susan S.",
        "Veglia, Gianluigi",
    ],
}


def parse_table(path):
    """Read this deposit's Sparky tables, not a generic NMR file adapter."""
    rows, rejected = {}, []
    for line_number, line in enumerate(path.read_text().splitlines(), 1):
        fields = line.split()
        if not fields or fields[0] == "Assignment":
            continue
        match = re.fullmatch(r"([ACDEFGHIKLMNPQRSTVWY])(\d+)N-HN", fields[0])
        if match is None:
            rejected.append(
                {
                    "line": line_number,
                    "assignment": fields[0],
                    "reason": "unrecognized_assignment",
                }
            )
            continue
        if len(fields) < 3:
            raise ValueError(f"missing shift columns: {path.name}:{line_number}")
        identity = (int(match[2]), match[1])
        if identity in rows:
            raise ValueError(f"duplicate assignment: {path.name}:{line_number}")
        # The deposited header is w1=15N, w2=1H; AlloMT expects proton first.
        rows[identity] = allo.AmideShift(float(fields[2]), float(fields[1]))
    return rows, rejected


def receive(directory):
    import numpy as np

    manifest = json.loads(MANIFEST.read_text())
    panels, tables = {}, {}
    for folder, entries in manifest["panels"].items():
        parsed, rejected = [], {}
        for entry in entries:
            path = directory / entry["path"]
            verify_digest(path, entry["sha256"])
            rows, exclusions = parse_table(path)
            parsed.append(rows)
            rejected[entry["path"]] = exclusions
        tables[folder] = parsed
        identities = sorted(set().union(*parsed))
        names = {}
        for number, amino in identities:
            names.setdefault(number, set()).add(amino)
        conflicts = {
            number: sorted(values)
            for number, values in names.items()
            if len(values) > 1
        }
        profiles = tuple(
            allo.NMRShiftProfile(
                allo.ResidueIdentity("A", str(number), amino),
                tuple(row.get((number, amino)) for row in parsed),
                f"doi:{DATA['doi']}; {folder}; original deposited assignments",
            )
            for number, amino in identities
            if number not in conflicts
        )
        context = allo.NMRShiftContext(
            DATA["doi"],
            folder,
            "300 K; deposited aligned amide ppm; four ligand conditions",
            "Readme alignment anchors: WT Ser262, chimera Glu311; missing or conflicting assignments are not repaired",
        )
        analysis = allo.analyze_chesca_correlations(
            context, conditions=CONDITIONS, profiles=profiles
        )
        svd = allo.decompose_chesca_shifts(
            context,
            conditions=CONDITIONS,
            profiles=profiles,
            reference_condition="apo",
            array_backend=np,
        )
        excluded = {r for r, _ in analysis.excluded}
        eligible = tuple(p.residue for p in profiles if p.residue not in excluded)
        condition = allo.compare_chesca_condition_groups(
            analysis,
            residues=eligible,
            labels=tuple(
                allo.NMRConditionLabel(
                    c,
                    c,
                    None,
                    "deposited ligand composition; activity labels unavailable",
                )
                for c in CONDITIONS
            ),
            absolute_correlation_cutoff=0.98,
        )
        informative_loo = [p for p in analysis.pairs if p.linked]
        panels[folder] = {
            "kind": "within-panel descriptive replay; representations of JC are not independent constructs",
            "assignment_counts": [len(row) for row in parsed],
            "unrecognized_assignments": rejected,
            "conflicting_identity_positions": conflicts,
            "profiles": len(profiles),
            "eligible_profiles": len(eligible),
            "excluded": [(asdict(r), why) for r, why in analysis.excluded],
            "pair_count": len(analysis.pairs),
            "linked_pair_count": sum(p.linked for p in analysis.pairs),
            "linked_pairs_stable_to_every_condition_deletion": sum(
                all(v is not None and abs(v) >= 0.98 for _, v in p.leave_one_out)
                for p in informative_loo
            ),
            "cluster_sizes": sorted((len(c) for c in analysis.clusters), reverse=True),
            "clusters": [[asdict(r) for r in cluster] for cluster in analysis.clusters],
            "svd": asdict(svd),
            "condition_comparison": {
                k: v for k, v in asdict(condition).items() if k != "analysis"
            },
            "correlation_credit": analysis.attribution,
        }
    # Verify, but never silently impose, the apparent +55 numbering relation.
    mapping = []
    for condition, short, full in zip(
        CONDITIONS, tables["JC_18-404"], tables["JC_1-404"], strict=True
    ):
        mismatches = []
        for (number, amino), shift in sorted(short.items()):
            received = full.get((number + 55, amino))
            if received != shift:
                mismatches.append(
                    {
                        "short_assignment": (number, amino),
                        "full_expected_number": number + 55,
                        "short_shift": asdict(shift),
                        "full_shift": None if received is None else asdict(received),
                    }
                )
        mapping.append(
            {"condition": condition, "tested": len(short), "mismatches": mismatches}
        )
    return {
        "protocol": "MolI/allomt#96, comment 23853; devguide/pka_nmr_receiving.md",
        "source": manifest,
        "panels": panels,
        "cross_construct_comparison": "withheld: unresolved assignment and duplicate-representation discrepancies; different alignment anchors",
        "apparent_offset55_audit": mapping,
        "limitations": "Known published outcomes; no complete figure-reproduction claim, matched activity labels, independent shift replicates, two-state population calibration or causal proof. Raw alternative tables retained without repairs.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bibtex", type=Path, required=True)
    args = parser.parse_args()
    import ackredit

    with ackredit.session("PKA deposited NMR panel"), allo.attribution():
        for source in (DATA, PAPER):
            ackredit.register_item(**source)
            ackredit.track_item(
                source["id"],
                roles=["data_source"],
                context={"license": "CC BY 3.0 US", "protocol": "MolI/allomt#96"},
            )
        result = receive(args.inputs)
        args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
