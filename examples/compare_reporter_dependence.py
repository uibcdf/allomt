"""When does a common state explain two remote reporters?"""

import argparse

from allomt import ReporterBlock, ReporterPairContext, compare_reporter_dependence

CONTEXT = ReporterPairContext(
    "analytical ensemble",
    "binary source reporter",
    "binary remote reporter",
    "shared conformational state",
    "reference and M at fixed conditions",
    "synchronous observations, each frame repeated twice",
)
PATTERNS = ((0, 0, 1, 1), (0, 1, 0, 1), (0, 1, 1, 0))


def _block(case, pair, modulator, triples):
    # Repetition introduces adjacent identical observations without adding pairs.
    x, y, z = zip(*(row for row in triples for _ in range(2)), strict=True)
    return ReporterBlock(
        CONTEXT, f"pair-{pair}", modulator, x, y, z, f"analytical {case} control"
    )


def _reversal():
    # Six different balanced X traces. Each is orthogonal to its reference Y.
    blocks = []
    for pair in range(6):
        x = tuple(v ^ (pair // 3) for v in PATTERNS[pair % 3])
        y = PATTERNS[(pair + 1) % 3]
        for modulator in (None, "M"):
            triples = (
                (a, b if modulator is None else a ^ z, z)
                for z in (0, 1)
                for a, b in zip(x, y, strict=True)
            )
            blocks.append(_block("reversal", pair, modulator, triples))
    return compare_reporter_dependence(
        CONTEXT, modulator="M", blocks=blocks, paired=True, max_permutations=720
    )


def _single_pair(case, before, after):
    return compare_reporter_dependence(
        CONTEXT,
        modulator="M",
        blocks=(_block(case, 0, None, before), _block(case, 0, "M", after)),
    )


def _mixture(states):
    # The reporters are independent in state zero and identical in state one.
    return (
        (x, x if z else y, z)
        for z in states
        for x, y in zip(*PATTERNS[:2], strict=True)
    )


def run():
    """Contrast shared motion, reversal, redistribution and missing support."""
    return {
        "shared motion": _single_pair(
            "shared motion",
            ((z, z, z) for z in (0, 1) for _ in range(4)),
            ((x, x, z) for z in (0, 1) for x in PATTERNS[0]),
        ),
        "reversal": _reversal(),
        "redistribution": _single_pair(
            "redistribution", _mixture((0, 0, 0, 1)), _mixture((0, 1, 1, 1))
        ),
        "missing support": _single_pair(
            "missing support", _mixture((0,)), _mixture((1,))
        ),
    }


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    rows = run()
    print("control          pooled (bits)   conditional (bits)   common-weight change")
    for name, result in rows.items():
        a, b = result.reference, result.treated
        change = result.standardized_change_bits
        print(
            f"{name:16} {a.marginal_bits:.3f} -> {b.marginal_bits:.3f}  "
            f"{a.conditional_bits:.3f} -> {b.conditional_bits:.3f}       "
            + ("unavailable" if change is None else f"{change:+.3f} bits")
        )
    reversal = rows["reversal"]
    for label, test in (
        ("reference", reversal.reference.conditional_test),
        ("treated", reversal.treated.conditional_test),
        ("paired change", reversal.paired_test),
    ):
        print(f"Reversal {label} tail = {test.extreme}/{test.permutations}")


if __name__ == "__main__":
    main()
