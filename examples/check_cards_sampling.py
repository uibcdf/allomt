"""Check CARDS synchrony, uncertainty and the effect of recording cadence."""

import argparse
from dataclasses import replace

from compare_cards import _angle

import allomt


def _trace(name, start, phase):
    # A quiet interval occupies half the classified frames. The remaining
    # frames are single-step intervals split on either side of the pause.
    return _angle(name, (1,) * start + (64,) + (1,) * (64 - start), phase)


def controls(starts, partners, stride=1):
    """Construct paired traces, retaining source indices when thinning."""
    rows = []
    for i, (a, b) in enumerate(zip(starts, partners, strict=True)):
        # Balance matching and inverted initial rotamers for even n.
        traces = (_trace("A", a, 0), _trace("B", b, i % 2))
        rows.append(
            allomt.CardsTrajectory(
                "binary controls",
                "burst timing",
                f"replicate-{i}",
                range(0, 130, stride),
                allomt.ThermodynamicQuantity(stride, "ps"),
                tuple(replace(d, angles=d.angles[::stride]) for d in traces),
                f"constructed pause starts {a}, {b} after the first change",
            )
        )
    return tuple(rows)


def run():
    starts = (0, 8, 16, 24, 32, 40)
    cases = {f"aligned {n}": controls(starts[:n], starts[:n]) for n in range(1, 7)}
    cases["common clock"] = controls((0,) * 6, (0,) * 6)
    cases["one displaced"] = controls(starts, (*starts[:-1], 24))
    for stride in (2, 3):
        cases[f"stride {stride}"] = controls(starts, starts, stride)
    return {
        name: allomt.assess_cards_sampling(
            rows,
            first="A",
            second="B",
            term="dd",
            max_permutations=720,
            max_bootstrap_fits=462,
        )
        for name, rows in cases.items()
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bibtex", action="store_true", help="Export the method references"
    )
    if parser.parse_args().bibtex:
        import ackredit

        with ackredit.session("CARDS sampling"), allomt.attribution():
            results = run()
            if any(r.attribution["status"] != "recorded" for r in results.values()):
                parser.error("Incomplete recording. Check the result attribution.")
            print(ackredit.get_attribution().report("bibtex"))
        return

    print(
        "case             frames       SS       DD   DD upper tail       DD bootstrap SD"
    )
    for name, result in run().items():
        frames = result.pair.dd.frames if result.pair.dd else 0
        ss = "n/a" if result.pair.ss is None else f"{result.pair.ss.normalized:.4f}"
        score = "n/a" if result.observed is None else f"{result.observed:.4f}"
        test = result.permutation
        tail = test.status if test.extreme is None else f"{test.extreme}/{test.draws}"
        spread = result.bootstrap.std
        sd = result.bootstrap.status if spread is None else f"{spread:.4f}"
        print(f"{name:16} {frames:6} {ss:>8} {score:>8}   {tail:19} {sd}")


if __name__ == "__main__":
    main()
