"""Query Sabueso by UniProt accession and attach explicitly reviewed observations."""

import argparse
import json
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

from replay_sabueso_allostery_evidence import PKLR, Observation, join, observations

PKM2 = "doi:10.7554/elife.45068"
TARGETS = ("P30613", "P14618")


def reviewed_observations():
    pklr = next(row for row in observations() if row.source == PKLR)
    pkm2 = Observation(
        "human PKM",
        "human PKM2, purified wild-type isoform",
        "amino-acid effector pocket",
        "L-phenylalanine",
        "steady-state PEP titration",
        "5 nM PKM2, 2 µM FBP, 5 mM ADP, plus 400 µM phenylalanine, pH 7.5, 37 °C",
        "change in kcat upon adding phenylalanine at fixed FBP",
        "1/s",
        (-166.4, -102.4),
        "decreased",
        PKM2,
        "Table 3, PKM2 FBP + Phe versus PKM2 FBP, enclosing the reported spreads",
    )
    return {TARGETS[0]: (pklr,), TARGETS[1]: (pkm2,)}


def query_target(client, accession, limit):
    from sabueso.core.errors import ConnectorError, RecordNotFoundError
    from sabueso.tools.db.europepmc import get_article, get_mentions

    try:
        mentions = get_mentions(accession, limit=limit, client=client)
    except RecordNotFoundError:
        acquisition = {"status": "source_returned_no_record"}
    except ConnectorError as error:
        acquisition = {"status": "retrieval_failed", "diagnostic": str(error)}
    else:
        acquisition = {"status": "retrieved", "source_record": mentions}
    mention_dois = {
        article.get("doi", "").lower()
        for article in acquisition.get("source_record", {})
        .get("record", {})
        .get("articles", ())
    }
    rows = reviewed_observations().get(accession, ())
    sources = {}
    for doi in sorted({row.source for row in rows}):
        source = {
            "also_in_accession_mentions": doi.removeprefix("doi:") in mention_dois
        }
        try:
            record = get_article(doi, client=client)
        except RecordNotFoundError:
            source["status"] = "source_returned_no_record"
        except ConnectorError as error:
            source.update(status="retrieval_failed", diagnostic=str(error))
        else:
            articles = record["record"]["articles"]
            matched = record["record"]["total_count"] == len(
                articles
            ) == 1 and articles[0].get("doi", "").lower() == doi.removeprefix("doi:")
            source.update(
                status="retrieved" if matched else "unresolved_identity",
                source_record=record,
            )
        sources[doi] = source
    verified = tuple(
        row for row in rows if sources[row.source]["status"] == "retrieved"
    )
    return {
        "accession": accession,
        "mention_lookup": acquisition,
        "reviewed_sources": sources,
        "assertions": join(sources, verified),
        "review_status": (
            "verified"
            if rows and len(verified) == len(rows)
            else "incomplete"
            if rows
            else "no_curated_observations"
        ),
    }


def study(path, accessions=TARGETS, *, limit=12, live=False):
    import sabueso
    from sabueso.tools.db.europepmc import OnlineEuropePMCClient

    if len(accessions) != len(set(accessions)):
        raise ValueError("request each target only once")
    if not 1 <= limit <= 100:
        raise ValueError("the example receives 1 to 100 mentions per target")
    with TemporaryDirectory(prefix="allomt-target-") as work:
        local = path if live else Path(work) / "archive.sqlite"
        if not live:
            copyfile(path, local)
        archive = sabueso.RetrievalArchive(local)
        mode = archive.recording() if live else archive.replaying()
        client = OnlineEuropePMCClient(timeout=12)
        with mode:
            results = [
                query_target(client, accession, limit) for accession in accessions
            ]
    return {"sabueso": sabueso.__version__, "targets": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--target", action="append")
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    if args.bibtex:
        import ackredit
        import sabueso

        with ackredit.session("Target allostery evidence"), sabueso.attribution():
            result = study(args.archive, args.target or TARGETS, live=args.record)
            if any(
                row["review_status"] == "incomplete"
                or row["mention_lookup"]["status"] == "retrieval_failed"
                for row in result["targets"]
            ):
                raise RuntimeError("incomplete bibliography for the reviewed targets")
            print(ackredit.get_attribution().report("bibtex"))
    else:
        report = study(args.archive, args.target or TARGETS, live=args.record)
        print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
