"""Query Sabueso by UniProt accession and attach explicitly reviewed observations."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

from replay_sabueso_allostery_evidence import PKLR, Observation, observations

import allomt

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


def curated_rows(path=None):
    """Read an explicit curation or adapt the two previously reviewed examples."""
    if path is not None:
        payload = json.loads(path.read_text())
        if payload.get("schema") != "allomt.target-curation@1":
            raise ValueError("unsupported target-curation schema")
        result = {}
        for accession, rows in payload["targets"].items():
            converted = []
            for row in rows:
                item = dict(row)
                item["context"] = allomt.AllosteryEvidenceContext(**item["context"])
                converted.append(allomt.AllosteryObservation(**item))
            result[accession] = tuple(converted)
        return result
    return {
        accession: tuple(
            allomt.AllosteryObservation(
                f"{accession}:{index}",
                allomt.AllosteryEvidenceContext(
                    accession,
                    row.construct,
                    row.site,
                    row.modulator,
                    row.assay,
                    row.condition,
                    row.endpoint,
                    row.unit,
                ),
                row.direction or "uncertain",
                row.source,
                row.location,
                basis="control" if row.control else "experimental",
                interval=row.interval,
            )
            for index, row in enumerate(rows)
        )
        for accession, rows in reviewed_observations().items()
    }


def publication(receipt, source_id):
    """Map native metadata to a detached bibliography without guessing names."""
    article = receipt["source_record"]["record"]["articles"][0]
    result = {
        "id": source_id,
        "type": "article",
        "doi": article["doi"],
        "title": article["title"],
    }
    authors = article.get("authorList", {}).get("author", [])
    if authors and all(row.get("firstName") and row.get("lastName") for row in authors):
        result["authors"] = [
            f"{row['lastName']}, {row['firstName']}" for row in authors
        ]
    if str(article.get("pubYear", "")).isdigit():
        result["year"] = int(article["pubYear"])
    return result


def query_target(client, accession, limit, rows=None):
    from sabueso.core.errors import ConnectorError, RecordNotFoundError
    from sabueso.tools.db.europepmc import get_article, get_mentions

    rows = curated_rows().get(accession, ()) if rows is None else tuple(rows)
    # Validate target mappings before making any acquisition request.
    allomt.assemble_target_evidence(accession, observations=rows, sources=())
    source_ids = {row.source_id for row in rows if row.basis != "control"}
    if any(not doi.startswith("doi:") for doi in source_ids):
        raise ValueError("this Europe PMC driver requires explicit doi: source IDs")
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
    sources = {}
    for doi in sorted(source_ids):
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
    dossier = allomt.assemble_target_evidence(
        accession,
        observations=rows,
        sources=tuple(
            allomt.EvidenceSourceReceipt(
                doi, source["status"], doi if source["status"] == "retrieved" else None
            )
            for doi, source in sources.items()
        ),
        bibliography=tuple(
            publication(source, doi)
            for doi, source in sources.items()
            if source["status"] == "retrieved"
        ),
    )
    return {
        "accession": accession,
        "mention_lookup": acquisition,
        "reviewed_sources": sources,
        "assertions": [asdict(row) for row in dossier.comparisons],
        "dossier": asdict(dossier),
        "review_status": (
            "verified"
            if dossier.status == "curated_evidence"
            else "incomplete"
            if rows
            else "no_curated_observations"
        ),
    }


def study(path, accessions=TARGETS, *, limit=12, live=False, curations=None):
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
                query_target(
                    client,
                    accession,
                    limit,
                    None if curations is None else curations.get(accession, ()),
                )
                for accession in accessions
            ]
    return {"sabueso": sabueso.__version__, "targets": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--target", action="append")
    parser.add_argument("--record", action="store_true")
    parser.add_argument(
        "--curation", type=Path, help="explicit allomt.target-curation@1 JSON"
    )
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    if args.bibtex:
        import ackredit
        import sabueso

        with (
            ackredit.session("Target allostery evidence"),
            sabueso.attribution(),
            allomt.attribution(),
        ):
            result = study(
                args.archive,
                args.target or TARGETS,
                live=args.record,
                curations=curated_rows(args.curation),
            )
            if any(
                row["review_status"] == "incomplete"
                or row["mention_lookup"]["status"] == "retrieval_failed"
                for row in result["targets"]
            ):
                raise RuntimeError("incomplete bibliography for the reviewed targets")
            print(ackredit.get_attribution().report("bibtex"))
    else:
        report = study(
            args.archive,
            args.target or TARGETS,
            live=args.record,
            curations=curated_rows(args.curation),
        )
        print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
