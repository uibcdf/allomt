"""Read the candidate axis and residue PRS ranks of a footprint report."""

from allomt import DesignAnalysis, DesignCandidate, ReceptorContext

RESIDUE_PRS = "residue_matched_contrast"


def recorded_footprints(row):
    prior = row["distal_footprints"]
    projection = prior["projection"]
    sites = {
        site["site_id"]: DesignCandidate(
            site["site_id"], tuple(site["atoms"]), tuple(site["groups"])
        )
        for parent in projection["pockets"]
        for site in parent["footprints"]
    }
    return DesignAnalysis(
        ReceptorContext(**projection["receptor"]),
        tuple(projection["functional_atoms"]),
        {
            label: tuple(atoms)
            for label, atoms in row["analysis"]["control_regions"].items()
        },
        tuple(sites.values()),
        prior["scores"],
        {RESIDUE_PRS: prior["residue_matched_priorities"]["ranks"][RESIDUE_PRS]},
        None,
        None,
        None,
    )
