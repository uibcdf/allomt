"""Archive Sabueso publication receipts and join explicit allostery observations."""

import argparse
import json
from collections import defaultdict
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

HSP90 = "doi:10.7554/elife.57180"
PKLR = "doi:10.1002/humu.23231"
UNRETURNED = "pubmed:999999999"


@dataclass(frozen=True)
class Observation:
    target: str
    construct: str
    site: str
    modulator: str
    assay: str
    condition: str
    endpoint: str
    unit: str
    interval: tuple[float, float]
    direction: str | None
    source: str
    location: str
    control: bool = False

    @property
    def context(self):
        return (
            self.target,
            self.construct,
            self.site,
            self.modulator,
            self.assay,
            self.condition,
            self.endpoint,
            self.unit,
            self.control,
        )


def observations():
    # Manually curated source locators and values. Sabueso receives the
    # bibliography by exact identifier and does not infer these measurements.
    first = Observation(
        "yeast Hsp90",
        "WT FRET reporter",
        "Aha1 interface",
        "Aha1",
        "smFRET",
        "low salt plus ATP, 3.5 µM Aha1",
        "closed population in the Aha1 arm",
        "dimensionless",
        (0.43, 0.53),
        "increased",
        HSP90,
        "Figure 2c and results, Aha1 contrast",
    )
    second = Observation(
        "human PKLR",
        "liver isoform, wild type",
        "FBP pocket",
        "FBP",
        "initial-rate PEP titration",
        "whole-protein alanine-scan wild type",
        "Qax for FBP",
        "dimensionless",
        (14.0, 14.4),
        "increased",
        PKLR,
        "Equation 3, wild-type value linked to PMID 28407397 in PYK-SubstitutionOME v4",
    )
    synthetic = replace(
        first,
        target="synthetic receptor",
        construct="synthetic WT",
        site="synthetic site",
        endpoint="condition contrast",
        interval=(0.08, 0.12),
        source="control:one",
        location="synthetic disagreement, observation 1",
        control=True,
    )
    conflict = replace(
        synthetic,
        interval=(-0.12, -0.08),
        direction="decreased",
        source="control:two",
        location="synthetic disagreement, observation 2",
    )
    return first, second, synthetic, conflict


def join(acquired, rows):
    """Keep every assertion and require a shared complete context for conflict."""
    groups = defaultdict(list)
    for row in rows:
        if (
            not row.control
            and acquired.get(row.source, {}).get("status") != "retrieved"
        ):
            raise ValueError(f"unverified publication for {row.source}")
        groups[row.context].append(row)
    return [
        {
            "context": context,
            "assertions": [asdict(row) for row in assertions],
            "opposing_directions": {"increased", "decreased"}
            <= {row.direction for row in assertions},
        }
        for context, assertions in groups.items()
    ]


def retrieve(archive, record):
    from sabueso.core.errors import ConnectorError, RecordNotFoundError
    from sabueso.tools.db.europepmc import OnlineEuropePMCClient, get_article

    mode = archive.recording() if record else archive.replaying()
    acquisition = {}
    client = OnlineEuropePMCClient(timeout=15)
    with mode:
        for ident in (HSP90, PKLR, UNRETURNED):
            try:
                payload = get_article(ident, client=client)
            except RecordNotFoundError:
                acquisition[ident] = {"status": "source_returned_no_record"}
            except ConnectorError as error:
                acquisition[ident] = {
                    "status": "retrieval_failed",
                    "diagnostic": str(error),
                }
            else:
                matches = payload["record"]["articles"]
                exact_doi = ident.removeprefix("doi:")
                if (
                    payload["record"]["total_count"] == 1
                    and len(matches) == 1
                    and matches[0].get("doi", "").lower() == exact_doi
                ):
                    acquisition[ident] = {
                        "status": "retrieved",
                        "source_record": payload,
                    }
                else:
                    acquisition[ident] = {
                        "status": "unresolved_identity",
                        "source_record": payload,
                    }
    return acquisition


def study(path, *, live=False):
    import sabueso

    if not live and not path.is_file():
        raise ValueError("use a recorded Sabueso retrieval archive for offline replay")
    if live:
        acquired = retrieve(sabueso.RetrievalArchive(path), True)
    else:
        # Initialize the provider on a disposable copy, including when the
        # shared recording is readable but immutable for this caller.
        with TemporaryDirectory(prefix="allomt-sabueso-") as work:
            local = Path(work) / "archive.sqlite"
            copyfile(path, local)
            acquired = retrieve(sabueso.RetrievalArchive(local), False)
    if any(acquired[ident]["status"] != "retrieved" for ident in (HSP90, PKLR)):
        return {
            "sabueso": sabueso.__version__,
            "acquisitions": acquired,
            "observations": None,
        }
    return {
        "sabueso": sabueso.__version__,
        "acquisitions": acquired,
        "observations": join(acquired, observations()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    if args.bibtex:
        import ackredit
        import sabueso

        with ackredit.session("Sabueso evidence acquisition"), sabueso.attribution():
            result = study(args.archive, live=args.record)
            if result["observations"] is None:
                raise RuntimeError("required publication metadata was unavailable")
            print(ackredit.get_attribution().report("bibtex"))
    else:
        print(
            json.dumps(study(args.archive, live=args.record), indent=2, allow_nan=False)
        )


if __name__ == "__main__":
    main()
