"""Exercise an AlloMT candidate comparison on the saved 1TCD provider handoff."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import molsysmt as msm
from elastnetmt import PerturbationResponse, summarize_prs_robustness

from allomt import ReceptorContext, compare_site_regions, compare_site_states


def main(report_path: Path, chain: str):
    """Compare fixed pockets across settings and inspect the leading contrast."""
    report = json.loads(report_path.read_text())
    source = report["input"]
    fixture = Path(msm.systems["TcTIM"][source["file"]])
    if sha256(fixture.read_bytes()).hexdigest() != source["sha256"]:
        raise ValueError(
            "the 1TCD fixture and the PRS handoff use different input bytes"
        )
    frame = source["structure_index"]
    system = msm.convert(fixture, to_form="molsysmt.MolSys", structure_indices=frame)
    groups = tuple(msm.get(system, element="atom", group_index=True))
    reference = ReceptorContext(source["sha256"], "A+B", groups, structure_index=frame)

    archives = {
        f"{row['cutoff_angstrom']} A, {row['n_modes']} modes": row["archives"]
        for row in report["configurations"]
        if row["chain"] == chain
    }
    responses = {
        label: PerturbationResponse.load(report_path.parent / paths["full"])
        for label, paths in archives.items()
    }
    # Equal-size, disjoint selections exercise mapping and missing coverage.
    # The receiver choices here are geometric controls for software verification.
    axis = report["receivers"][chain]
    functional_atoms = axis[:2]
    result = compare_site_regions(
        responses,
        receptor=reference,
        sites=report["pockets"]["contact_atoms"],
        functional_atoms=functional_atoms,
        control_regions={"chain end": axis[-2:], "chain midpoint": axis[100:102]},
    )
    print("Site\tPRS rank range\tFunctional-minus-control range")
    for site in result.sites:
        rank_range = result.functional.rank_ranges.get(site.site_id)
        print(f"{site.site_id}\t{rank_range}\t{site.contrast_range}")

    preferred = next(
        (site for site in result.sites if site.contrast_range is not None), None
    )
    if preferred is None:
        return

    label = next(iter(responses))
    relaxed = PerturbationResponse.load(report_path.parent / archives[label]["relaxed"])
    paired = compare_site_states(
        responses[label],
        relaxed,
        reference_receptor=reference,
        member_receptor=ReceptorContext(
            f"{source['sha256']} (relaxed subsystem)",
            "A+B",
            groups,
            structure_index=frame,
        ),
        site_id=preferred.site_id,
        site_atoms=preferred.site_atoms,
        functional_atoms=functional_atoms,
        atom_map={atom: atom for atom in range(len(groups))},
        summarize=summarize_prs_robustness,
    )
    profile = result.functional.configurations[0].assessment
    site = next(site for site in profile.sites if site.site_id == preferred.site_id)
    assert paired.reference.sites[0].site_atoms == site.site_atoms
    print(f"\nFull to relaxed model check for {site.site_id} at {label}")
    print("Receiver atom\tNormalized PRS change")
    for row in paired.changes:
        print(f"{row.reference_atom}\t{row.normalized_prs_change}")
    print(
        f"Original site selection available for handoff: {len(site.site_atoms)} atoms"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "report", type=Path, help="report.json from the ElastNetMT 1TCD handoff"
    )
    parser.add_argument("--chain", choices=("A", "B"), default="A")
    options = parser.parse_args()
    main(options.report, options.chain)
