"""Separate family-wide and pair-specific sequence associations."""

import argparse
from itertools import product

import allomt


def control(rows, *, reweight=True):
    """Map the first two pairs to the same region definitions in each control."""
    ids = tuple(f"row-{i}" for i in range(len(rows)))
    residues = tuple(
        allomt.ResidueIdentity("A", str(i + 1), letter)
        for i, letter in enumerate(rows[0])
    )
    alignment = allomt.ProteinAlignment(
        ids[0], ids, rows, residues, "constructed binary alignment"
    )
    return allomt.assess_site_coevolution(
        alignment,
        site=(residues[0], residues[2]),
        functional=(residues[1], residues[3]),
        reweight=reweight,
    )


def run():
    # x and y are independent binary labels. Either can also be interpreted
    # as a lineage label inherited by several positions in the same family.
    balanced = tuple(x * 2 + y * 2 for x, y in product("AC", repeat=2))
    redundant = balanced + (balanced[0],) * 8
    return {
        "two pairs": control(balanced),
        "common lineage": control(("AAAA", "CCCC")),
        "two vs four": control(
            tuple(x * 2 + y * 4 for x, y in product("AC", repeat=2))
        ),
        "oversampled": control(redundant, reweight=False),
        "weighted": control(redundant),
        "within A": control(balanced[:2]),
        "within C": control(balanced[2:]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bibtex", action="store_true", help="Export the method references"
    )
    if parser.parse_args().bibtex:
        import ackredit

        with ackredit.session("sequence controls"), allomt.attribution():
            results = run()
            if any(r.attribution["status"] != "recorded" for r in results.values()):
                parser.error("Incomplete recording. Check the result attribution.")
            print(ackredit.get_attribution().report("bibtex"))
        return

    print("case               rows    Meff  MI(1,4)  MIp(1,2)    MIp(3,4)")
    for name, result in run().items():
        first, cross, _, second = result.pairs
        scores = [
            f"{p.corrected_bits:+.4f}" if p.corrected_bits is not None else p.status
            for p in (first, second)
        ]
        print(
            f"{name:18} {len(result.weights):4} {result.effective_sequences:7.2f} "
            f"{cross.information_bits:8.4f} {scores[0]:>10} {scores[1]:>11}"
        )


if __name__ == "__main__":
    main()
