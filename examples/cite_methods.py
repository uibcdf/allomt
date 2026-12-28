"""Export the methods used in one workflow, optionally including Aurora A data."""

import argparse
import json

import compare_mechanism_controls as controls
import compare_reporter_fluctuations as fluctuations
import compare_two_state_exchange as exchange

import allomt


def calculate(include_aurora=False):
    """Compare the analytical methods and retain each calculation's bibliography."""
    results = [controls.forecast((0.75, 0.25), (1, 9))]
    results.extend(fluctuations.run().values())
    results.extend(exchange.run().values())
    if include_aurora:
        result, _ = exchange.aurora_a()
        results.extend(
            [result, result.compare_at_time(initial_population=0, delay=exchange.DELAY)]
        )
    return [result.attribution for result in results]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--aurora", action="store_true", help="Include the Aurora A rate replay"
    )
    parser.add_argument(
        "--bibtex", action="store_true", help="Export one bibliography with Ackredit"
    )
    args = parser.parse_args()
    if not args.bibtex:
        print(json.dumps(calculate(args.aurora), indent=2, ensure_ascii=False))
        return

    import ackredit

    with ackredit.session("AlloMT example"), allomt.attribution():
        records = calculate(args.aurora)
        if any(record["status"] != "recorded" for record in records):
            parser.error(
                "Incomplete recording. Omit --bibtex to inspect the offline records."
            )
        print(ackredit.get_attribution().report("bibtex"))


if __name__ == "__main__":
    main()
