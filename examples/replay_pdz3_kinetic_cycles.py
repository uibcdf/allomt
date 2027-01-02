"""Decompose the pinned PDZ3–CRIPT cycles into on-rate and off-rate terms."""

import argparse
import json
from dataclasses import asdict
from math import isclose, log
from pathlib import Path

from compare_pdz3_cript_coupling import (
    AUTHORS,
    DOI,
    SHEET,
    THERMAL_ENERGY,
    TITLE,
    WORKBOOK_SHA,
    _couplings,
    _finite_cell,
    _read_sheet,
)

import allomt as allo
from allomt._ackredit import record

SOURCE = {
    "id": f"doi:{DOI}",
    "doi": DOI,
    "type": "article",
    "title": TITLE,
    "authors": AUTHORS,
    "year": 2020,
}
MARGIN = log(1.25)


def _quantity(rows, row, column, error_column, scale, unit):
    value = _finite_cell(rows[row], column)
    if value is None:
        return None
    error = _finite_cell(rows[row], error_column)
    if error is not None and error < 0:
        raise ValueError(f"negative reported variability in {error_column}{row}")
    bounds = (
        ((value - error) * scale, (value + error) * scale)
        if error is not None and value > error
        else None
    )
    return allo.ThermodynamicQuantity(value * scale, unit, bounds)


def _observation(rows, row, context, probe, role, mutation):
    ligand = "N-dansyl CRIPT 6-mer" + (
        f" {probe} substitution" if role in ("peptide", "double") else ""
    )
    return allo.BindingRateObservation(
        context,
        ligand,
        f"{mutation} / {role}",
        _quantity(rows, row, "C", "D", 1e6, "L/(mol*s)"),
        _quantity(rows, row, "E", "F", 1, "1/s"),
        f"Dataset S1B row {row}, {probe} contrast",
    )


def _summary(rows):
    complete = [row for row in rows if row["kd_log_ratio"] is not None]
    opposed = [
        row
        for row in complete
        if row["association_log_ratio"]["value"]
        * row["dissociation_log_ratio"]["value"]
        > 0
    ]
    return {
        "cycles": len(rows),
        "complete": len(complete),
        "opposing_affinity_contributions_at_point": len(opposed),
        "opposing_affinity_contributions_beyond_margin_in_both_rate_boxes": sum(
            row["directions"][0] in ("increased", "decreased")
            and row["directions"][0] == row["directions"][1]
            for row in complete
        ),
        "small_point_affinity_cycle_with_larger_rate_term": sum(
            abs(row["kd_log_ratio"]["value"])
            <= MARGIN
            < max(
                abs(row[name]["value"])
                for name in ("association_log_ratio", "dissociation_log_ratio")
            )
            for row in complete
        ),
    }


def evaluate(path):
    rows = _read_sheet(path)
    if rows[2]["C"] != "kon (s-1 µM-1)" or rows[2]["E"] != "koff (s-1)":
        raise ValueError("unexpected S1B rate columns")
    context = allo.BindingCycleContext(
        "PSD-95 isolated PDZ3 F337W",
        "stopped-flow and displacement in 50 mM sodium phosphate pH 7.45, 21 mM KCl",
        allo.ThermodynamicQuantity(283.15, "K"),
        "1 mol/L",
    )
    panels = {}
    kd_checks = {}
    for probe, mutation, numbers, original in _couplings(rows):
        observations = [
            _observation(rows, row, context, probe, role, mutation)
            for row, role in zip(
                numbers, ("reference", "protein", "peptide", "double"), strict=True
            )
        ]
        contrast = allo.assess_kinetic_mutant_cycle(*observations, log_margin=MARGIN)
        result = asdict(contrast)
        for row, observation in zip(numbers, observations, strict=True):
            if row in kd_checks:
                continue
            declared = _quantity(rows, row, "G", "H", 1e-6, "mol/L")
            if declared is None:
                kd_checks[row] = None
                continue
            measured = allo.EquilibriumBindingObservation(
                context,
                observation.ligand,
                observation.condition,
                declared,
                "rate_derived",
                f"Dataset S1B G{row}, explicitly derived from the fitted rates",
            )
            check = allo.assess_binding_rates(
                observation, equilibrium=measured, log_tolerance=1e-10
            )
            if check.point_within_tolerance is not True:
                raise ValueError(
                    f"reported Kd differs from koff/kon for row {row}: {check.equilibrium_log_residual}"
                )
            kd_checks[row] = check.equilibrium_log_residual.value
        if original is not None:
            restored = -THERMAL_ENERGY * contrast.kd_log_ratio.value
            expected = original["coupling_kcal_mol"]
            if not isclose(restored, expected, rel_tol=1e-10, abs_tol=1e-12):
                raise ValueError(
                    f"rate-based reconstruction disagrees for {probe} {mutation}"
                )
        else:
            restored = None
        result.update(
            {
                "mutation": mutation,
                "source_rows": numbers,
                "published_coupling_kcal_mol": None
                if original is None
                else original["coupling_kcal_mol"],
                "restored_author_sign_kcal_mol": restored,
            }
        )
        panels.setdefault(probe, []).append(result)
    return {
        "source_doi": DOI,
        "workbook_sha256": WORKBOOK_SHA,
        "worksheet": SHEET,
        "rate_box": "point ± the printed error where this yields positive bounds; descriptive sensitivity",
        "log_margin": MARGIN,
        "rate_derived_kd_checks_by_row": kd_checks,
        "summary": {probe: _summary(panel) for probe, panel in panels.items()},
        "cycles": panels,
        "attribution": record("pdz3_kinetic_cycle_workbook", sources=(SOURCE,)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bibtex", type=Path)
    args = parser.parse_args()
    if args.bibtex is None:
        report = evaluate(args.workbook)
    else:
        import ackredit

        with ackredit.session("PDZ3–CRIPT kinetic cycles"), allo.attribution():
            report = evaluate(args.workbook)
            args.bibtex.write_text(ackredit.get_attribution().report("bibtex"))
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
