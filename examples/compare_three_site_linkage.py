"""Check the pairwise prediction and seven analytical three-site models."""

import argparse
from itertools import combinations

import allomt

CONTEXT = allomt.BindingCycleContext(
    "synthetic receptor",
    "fixed activities",
    allomt.ThermodynamicQuantity(300, "K"),
    "1 mol/L",
)
SITES = ("A", "B", "C")
PATTERNS = tuple(key for n in range(3) for key in combinations(SITES, n))


def controls():
    """Keep ABC outside the prediction inputs, even for a neutral model."""
    base = dict(zip(PATTERNS, (1, 2, 3, 4, 12, 4, 9), strict=True))
    unit = dict.fromkeys(PATTERNS, 1)

    # Two conformations with conditionally independent binding at all three sites.
    def mixture(n):
        return (1 + 3**n) / 2

    cases = {
        "pairwise": (base, 18),
        "enhanced": (base, 72),
        "reversed AB": (base, 4.5),
        "independent": (unit, 1),
        "triple only": (unit, 4),
        "same totals": (unit | {("A", "B"): 0.5, ("B", "C"): 1.5}, 1),
        "mixture": ({k: mixture(len(k)) for k in PATTERNS}, mixture(3)),
    }
    for name, (weights, triple) in cases.items():
        kwargs = dict(
            sites=SITES, provenance=f"synthetic {name} model, vacant weight 1"
        )
        prediction = allomt.predict_pairwise_triple_weight(
            CONTEXT, weights=weights, **kwargs
        )
        result = allomt.assess_three_site_linkage(
            CONTEXT, weights=weights | {SITES: triple}, **kwargs
        )
        yield name, prediction, result


def show():
    print(
        "Model           ABC pairwise  ABC supplied   AB|0   AB|C    factor   coupling change"
    )
    for name, prediction, row in controls():
        ab = row.pairs[0]
        change = row.coupling_change
        print(
            f"{name:15} {prediction.predicted_weight:12.5g} {dict(row.weights)[SITES]:13g}"
            f" {ab.when_vacant:6g} {ab.when_occupied:6g} {row.three_site_factor:9.6f}"
            f" {change.value:z10.5f} {change.unit}"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    if args.bibtex:
        import ackredit

        with ackredit.session("three-site controls"), allomt.attribution():
            rows = list(controls())
            if any(
                result.attribution["status"] != "recorded"
                for _, *results in rows
                for result in results
            ):
                raise RuntimeError("missing three-site attribution")
            print(ackredit.get_attribution().report("bibtex"))
    else:
        show()


if __name__ == "__main__":
    main()
