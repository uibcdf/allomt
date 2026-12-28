"""Check reporter dependence against known sampling distributions, without simulation."""

import argparse
import json
from math import comb, fsum, sqrt

from allomt import ReporterBlock, ReporterPairContext, compare_reporter_dependence

ALPHA = 0.05


def _context(sampling, states=(0, 1)):
    return ReporterPairContext(
        "analytical reporter pair",
        "binary X",
        "binary Y",
        "state Z",
        "reference and M",
        sampling,
        required_driver_states=states,
    )


def _null_moments(n, compare):
    """Enumerate every table for n independent draws of two fair bits."""
    context = _context("independent draws in a single state", (0,))
    flat = ReporterBlock(
        context, "ref", None, (0, 0, 1, 1), (0, 1, 0, 1), (0,) * 4, "uniform table"
    )
    first, second = [], []
    for a in range(n + 1):
        for b in range(n - a + 1):
            for c in range(n - a - b + 1):
                d = n - a - b - c
                table = ReporterBlock(
                    context,
                    "sample",
                    "M",
                    (0,) * (a + b) + (1,) * (c + d),
                    (0,) * a + (1,) * b + (0,) * c + (1,) * d,
                    (0,) * n,
                    "counts of 00, 01, 10, 11",
                )
                result = compare(context, modulator="M", blocks=(flat, table))
                bits = result.treated.conditional_bits
                weight = comb(n, a) * comb(n - a, b) * comb(n - a - b, c) / 4**n
                first.append(weight * bits)
                second.append(weight * bits**2)
    mean = fsum(first)
    return {"mean_bits": mean, "sd_bits": sqrt(fsum(second) - mean**2)}


def _contrast(moments, before, after):
    """Moments of the difference for independent arms with fixed state counts."""
    raw = variance = common = common_variance = 0
    for n, m in zip(before, after, strict=True):
        a, b = moments[n], moments[m]
        p, q = n / sum(before), m / sum(after)
        w = (p + q) / 2
        raw += q * b["mean_bits"] - p * a["mean_bits"]
        variance += (q * b["sd_bits"]) ** 2 + (p * a["sd_bits"]) ** 2
        common += w * (b["mean_bits"] - a["mean_bits"])
        common_variance += w**2 * (b["sd_bits"] ** 2 + a["sd_bits"] ** 2)
    return {
        "reference_counts": before,
        "treated_counts": after,
        "raw_mean_bits": raw,
        "raw_sd_bits": sqrt(variance),
        "standardized_mean_bits": common,
        "standardized_sd_bits": sqrt(common_variance),
    }


def _coverage(blocks, length, persistence, compare=compare_reporter_dependence):
    """Two independent arms with a state occupied one eighth of the time."""

    # Each block starts afresh. A step keeps Z or redraws from stationarity.
    def only(p):
        stay = persistence + (1 - persistence) * p
        return (p * stay ** (length - 1)) ** blocks

    a, b = only(7 / 8), only(1 / 8)
    # All paths visiting the same set of states have the same coverage
    # decision. Send one representative of each support to the public API.
    context = _context("one observation per visited state")
    supports = {(0,): a, (1,): b, (0, 1): 1 - a - b}
    probabilities = {"complete": 0.0, "unobserved_required": 0.0, "unshared": 0.0}

    def observed(modulator, states):
        constant = (0,) * len(states)
        return ReporterBlock(
            context, "example", modulator, constant, constant, states, "support only"
        )

    for before, p in supports.items():
        for after, q in supports.items():
            result = compare(
                context,
                modulator="M",
                blocks=(observed(None, before), observed("M", after)),
            )
            if result.standardized_change_bits is not None:
                category = "complete"
            elif result.unobserved_required_states:
                category = "unobserved_required"
            else:
                category = "unshared"
            probabilities[category] += p * q
    return {
        "blocks_per_arm": blocks,
        "frames_per_block": length,
        "persistence": persistence,
        **probabilities,
    }


def _assignment(
    pairs, treated_reversals, *, repeat=1, copies=1, compare=compare_reporter_dependence
):
    """Assign one reversal and one independent table to each matched pair."""
    context = _context(f"repeat each frame {repeat} times, {copies} copies per pair")

    def trace(values):
        return tuple(value for value in values for _ in range(repeat))

    x = trace((0, 0, 1, 1) * 2)
    z = trace((0,) * 4 + (1,) * 4)
    flat = trace((0, 1, 0, 1) * 2)
    reversal = tuple(i ^ j for i, j in zip(x, z, strict=True))
    records = []
    for pair in range(pairs):
        for copy in range(copies):
            # copies > 1 deliberately gives a duplicate pair a spurious new ID.
            key = f"{pair}-{copy}"
            for modulator in (None, "M"):
                coupled = (modulator == "M") == (pair < treated_reversals)
                records.append(
                    ReporterBlock(
                        context,
                        key,
                        modulator,
                        x,
                        reversal if coupled else flat,
                        z,
                        f"analytical pair {pair}, copy {copy}",
                    )
                )
    return compare(
        context,
        modulator="M",
        blocks=records,
        paired=True,
        test_within=False,
        max_permutations=1024,
    )


def _detection(pairs, compare, *, repeat=1, copies=1):
    """Integrate the actual paired decisions over all possible orientations."""
    tails = []
    for k in range(pairs + 1):
        result = _assignment(pairs, k, repeat=repeat, copies=copies, compare=compare)
        if result.paired_test.status != "exact":
            raise ValueError("the control needs complete paired enumeration")
        tails.append(result.paired_test.p_value)
    rejected = [k for k, p_value in enumerate(tails) if p_value <= ALPHA]

    def probability(q):
        # There are still only 'pairs' independent orientations, even in the
        # deliberate error where a test treats copies as independent.
        return fsum(comb(pairs, k) * q**k * (1 - q) ** (pairs - k) for k in rejected)

    return {
        "independent_pairs": pairs,
        "frame_repeats": repeat,
        "copies_as_pairs": copies,
        "minimum_p": min(tails),
        "rejected_counts": rejected,
        "false_positive": probability(0.5),
        "power_75": probability(0.75),
        "power_100": probability(1.0),
    }


def run():
    """Return probabilities and moments for the fixed analytical study."""
    credits = {}

    def compare(context, **options):
        result = compare_reporter_dependence(context, **options)
        # Keep one original capture per executed branch and recording status.
        record = result.attribution
        key = record["status"], tuple(item["id"] for item in record["references"])
        credits.setdefault(key, {"comparisons": 0, "attribution": record})[
            "comparisons"
        ] += 1
        return result

    moments = {n: _null_moments(n, compare) for n in (4, 8, 16, 28)}
    return {
        "single_state_null": moments,
        "redistribution": _contrast(moments, (16, 16), (28, 4)),
        "matched_counts": _contrast(moments, (16, 4), (16, 4)),
        "coverage": [
            _coverage(blocks, 16 // blocks, rho, compare)
            for rho in (0, 0.9, 1)
            for blocks in (1, 4, 16)
        ],
        "paired_alpha": ALPHA,
        "paired": [_detection(n, compare) for n in (3, 5, 6, 8, 10)],
        "repeated_frames": _detection(3, compare, repeat=2),
        "invalid_duplicated_pairs": _detection(3, compare, copies=2),
        "method_credits": list(credits.values()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bibtex",
        action="store_true",
        help="Run with Ackredit and export the bibliography",
    )
    if not parser.parse_args().bibtex:
        print(json.dumps(run(), indent=2, allow_nan=False))
        return

    import ackredit

    import allomt

    with ackredit.session("AlloMT sampling controls"), allomt.attribution():
        report = run()
        if any(
            row["attribution"]["status"] != "recorded"
            for row in report["method_credits"]
        ):
            parser.error("Incomplete recording. Omit --bibtex for the offline report.")
        print(ackredit.get_attribution().report("bibtex"))


if __name__ == "__main__":
    main()
