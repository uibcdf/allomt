"""Compare projected Hsp90 population and exchange changes on held-out videos."""

import argparse
import json
import re
from collections import defaultdict
from dataclasses import dataclass
from math import isfinite, log
from pathlib import Path, PurePosixPath
from statistics import mean
from zipfile import ZipFile

from _conformer_sources import verify_digest

import allomt

DIGEST = "59d567d0cb496d802b2e18a6cfe344d0a04d67faf984272a1e595b26a631e3f4"
SOURCE = "https://cdn.elifesciences.org/articles/57180/elife-57180-fig2-data1-v1.zip"
DOI = "10.7554/eLife.57180"
ARMS = ("atp_loSalt", "atpAha1_loSalt")
FRAME_PERIOD = 0.2
LAGS = (1, 4)
MODULATOR = "Aha1"
CONDITIONS = "Matched Hsp90 smFRET low salt with ATP, Schmid and Hugel Figure 2"
CONTEXTS = tuple(
    allomt.StatePopulationContext("yeast Hsp90 reporter", name, definition, CONDITIONS)
    for name, definition in (
        ("low", "proximity <= 0.30"),
        ("high", "proximity >= 0.60"),
    )
)


@dataclass(frozen=True)
class Study:
    directory: str
    arms: tuple[str, str]
    modulator: str
    contexts: tuple
    source_figure: int


STUDIES = {
    "aha1": Study("Aha1", ARMS, MODULATOR, CONTEXTS, 2),
    "a577i": Study(
        "pointMut",
        ("atp", "atp577I"),
        "A577I",
        tuple(
            allomt.StatePopulationContext(
                context.target,
                context.state,
                context.state_definition,
                "Hsp90 ATP, wild type versus A577I, Schmid and Hugel Figure 3",
            )
            for context in CONTEXTS
        ),
        3,
    ),
}


def observed_state(channels):
    donor, acceptor, direct_acceptor = channels
    denominator = donor + acceptor
    if not all(map(isfinite, channels)) or direct_acceptor <= 0 or denominator <= 0:
        return None
    proximity = acceptor / denominator
    if proximity <= 0.30:
        return 0
    if proximity >= 0.60:
        return 1
    return None


def counts_from_archive(path, study=STUDIES["aha1"]):
    verify_digest(path, DIGEST)
    videos = {
        arm: defaultdict(
            lambda: {
                "molecules": 0,
                "frames": [0, 0, 0],
                "counts": {lag: [0, 0, 0, 0] for lag in LAGS},
            }
        )
        for arm in study.arms
    }
    with ZipFile(path) as archive:
        seen = set()
        for name in sorted(archive.namelist()):
            member = PurePosixPath(name)
            if (
                len(member.parts) != 4
                or member.parts[:2] != ("smFRETdatasets", study.directory)
                or member.parts[2] not in videos
                or member.suffix != ".dat"
            ):
                continue
            if name in seen:
                raise ValueError("duplicate trace")
            seen.add(name)
            movie = re.fullmatch(r"o_g_x\d+_y\d+_M(\d+)\.dat", member.name)
            if movie is None:
                raise ValueError(f"no video identifier for {member.name}")
            record = videos[member.parts[2]][int(movie[1])]
            header, columns, *lines = archive.read(name).splitlines()
            if not header.startswith(b"//") or columns.split() != [
                b"//<d_d>",
                b"<a_d>",
                b"<a_a>",
            ]:
                raise ValueError(f"unexpected channels in {member.name}")
            trace = [
                observed_state(tuple(map(float, line.split())))
                for line in lines
                if line.strip()
            ]
            record["molecules"] += 1
            for value in trace:
                record["frames"][2 if value is None else value] += 1
            for lag, counts in record["counts"].items():
                for first, last in zip(trace, trace[lag:]):
                    if first is not None and last is not None:
                        counts[2 * first + last] += 1
    return videos


def fit(videos):
    """Estimate the coarse two-state dynamics from adjacent resolved pairs."""
    if len(videos) < 2:
        raise ValueError("expected more than one training video")
    c00, c01, c10, c11 = map(sum, zip(*(v["counts"][1] for v in videos), strict=True))
    if not c01 or not c10:
        raise ValueError("both observed directions must occur in training")
    entry, exit_ = c01 / (c00 + c01), c10 / (c10 + c11)
    total = entry + exit_
    if not 0 < total < 1:
        raise ValueError(
            "transition estimate does not embed in a positive two-state exchange"
        )
    return entry / total, -log(1 - total) / FRAME_PERIOD


def model(reference, treated, study=STUDIES["aha1"]):
    # The rows use jointly fitted point rates. A table of observations
    # alone supplies no joint rate bounds for a direction verdict.
    rates = []
    for index, origin in enumerate(study.contexts):
        context = allomt.StateKineticContext(
            origin,
            "transition_rate",
            "projected two-state exchange",
            study.contexts[1 - index],
        )
        observations = []
        for ligand, (p, total) in ((None, reference), (study.modulator, treated)):
            rate = (p if index == 0 else 1 - p) * total
            observations.append(
                allomt.StateKineticEstimate(
                    context,
                    ligand,
                    allomt.ThermodynamicQuantity(rate, "1/s"),
                    f"{DOI} Fig. {study.source_figure} traces, training videos only",
                )
            )
        rates.append(
            allomt.compare_state_kinetics(
                context, modulator=study.modulator, observations=observations
            )
        )
    return allomt.compare_two_state_exchange(*rates)


def brier(counts, predictions):
    n00, n01, n10, n11 = counts
    low, high = predictions
    return (
        n00 * low**2 + n01 * (1 - low) ** 2 + n10 * high**2 + n11 * (1 - high) ** 2
    ) / sum(counts)


def evaluate(videos, study=STUDIES["aha1"]):
    training = {
        arm: [video for number, video in videos[arm].items() if number % 2]
        for arm in study.arms
    }
    reference, treated = (fit(training[arm]) for arm in study.arms)
    models = {
        "unchanged": model(reference, reference, study),
        "population": model(reference, (treated[0], reference[1]), study),
        "exchange": model(reference, (reference[0], treated[1]), study),
        "both": model(reference, treated, study),
    }
    evaluation = {}
    for lag in LAGS:
        delay = allomt.ThermodynamicQuantity(lag * FRAME_PERIOD, "s")
        heldout = {
            n: row["counts"][lag]
            for n, row in videos[study.arms[1]].items()
            if n % 2 == 0
        }
        heldout = {
            n: counts
            for n, counts in heldout.items()
            if all((sum(counts[:2]), sum(counts[2:])))
        }
        if len(heldout) < 2:
            raise ValueError("insufficient held-out videos with both starting states")
        rows = {}
        for name, result in models.items():
            forecast = tuple(
                result.compare_at_time(
                    initial_population=initial, delay=delay
                ).treated.estimate.value
                for initial in (0, 1)
            )
            scores = {
                n: brier(counts, forecast) for n, counts in sorted(heldout.items())
            }
            rows[name] = {
                "predicted_high": forecast,
                "by_video": scores,
                "mean_brier": mean(scores.values()),
            }
        comparison = [
            (n, counts[1] / sum(counts[:2]), counts[3] / sum(counts[2:]))
            for n, counts in sorted(heldout.items())
        ]
        evaluation[lag] = {"models": rows, "observed_high_by_video": comparison}
    return {
        "training_fit": {"reference": reference, "treated": treated},
        "videos": dict(
            zip(
                study.arms,
                (dict(sorted(videos[arm].items())) for arm in study.arms),
                strict=True,
            )
        ),
        "heldout": evaluation,
    }, models


def run(path, study=STUDIES["aha1"]):
    return evaluate(counts_from_archive(path, study), study)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--study", choices=STUDIES, default="aha1")
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    study = STUDIES[args.study]
    if args.bibtex:
        import ackredit

        with ackredit.session("Hsp90 video holdout"), allomt.attribution():
            _, models = run(args.archive, study)
            if any(
                result.attribution["status"] != "recorded" for result in models.values()
            ):
                raise RuntimeError("missing exchange credit")
            item = "elife:57180:fig2-data1-v1"
            ackredit.register_item(
                id=item,
                type="dataset",
                title="Hsp90 smFRET traces, Figure 2 source data 1",
                authors=["Schmid, Sonja", "Hugel, Thorsten"],
                year=2020,
                url=SOURCE,
            )
            ackredit.track_item(
                item, roles=["data_source"], context={"sha256": DIGEST, "doi": DOI}
            )
            ackredit.register_item(
                id=f"doi:{DOI.lower()}",
                type="article",
                title="Controlling protein function by fine-tuning conformational flexibility",
                authors=["Schmid, Sonja", "Hugel, Thorsten"],
                year=2020,
                journal="eLife",
                doi=DOI,
            )
            ackredit.track_item(f"doi:{DOI.lower()}", roles=["data_source"])
            metric = "brier1950:probability-forecast-verification"
            ackredit.register_item(
                id=metric,
                type="article",
                title="Verification of Forecasts Expressed in Terms of Probability",
                authors=["Brier, Glenn W."],
                year=1950,
                journal="Monthly Weather Review",
                volume="78",
                pages="1--3",
                doi="10.1175/1520-0493(1950)078<0001:VOFEIT>2.0.CO;2",
            )
            ackredit.track_item(metric, roles=["scientific_criterion"])
            print(ackredit.get_attribution().report("bibtex"))
    else:
        result, _ = run(args.archive, study)
        print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
