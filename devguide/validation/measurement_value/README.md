# R22 execution receipt

AlloMT #99, 2027-01-01. [Scientific scope, protocols and results](../../measurement_value.md)

Three executable cases use the shared `MolI_dev@3.14` profile and pinned inputs.
The PKA parser verifies the [table hashes](../nmr_functional_validation/pka-inputs.json).
The LacI reader verifies the previously received source table under
`references/independent_allostery/laci-compiled.csv` in the
[shared data root](../../shared_development_data.md). The assembly case uses
constructed observations and also executes without Python site initialization.
Ackredit distinguishes the original criteria, executed branches and datasets.

The bounded scientific checks use one native thread, niceness 17,
a 4 GiB address-space ceiling and a 60-second wall limit per process.
Separate full-suite, CI and installed-package gates remain tracked
under their owners.

## Reproduce

Use `PYTHONPATH=src:examples` and the existing pytest-receptor provider path
when required. Set `inputs` to the shared data root and `output` to an owned
scratch directory.

```bash
python examples/compare_laci_measurement_value.py \
  --table "$inputs/references/independent_allostery/laci-compiled.csv" \
  --output "$output/laci.json" --bibtex "$output/laci.bib"
python examples/compare_pka_nuclear_thresholds.py \
  --inputs "$inputs/references/pka_nmr/tables" \
  --output "$output/pka.json" --bibtex "$output/pka.bib"
python -B -S examples/check_absolute_assembly_activity.py --output "$output/assembly.json"
ALLOMT_MILESTONE_DATA="$inputs" python -m pytest --receptor=llm \
  tests/test_measurement_value.py tests/test_paired_evidence.py \
  tests/test_evidence_calibration.py tests/test_nmr_functional_validation.py \
  tests/test_nmr_model_discrimination.py tests/test_sequential_validation.py \
  tests/test_mechanism_planning.py tests/test_assembly_function.py \
  tests/test_method_credit.py tests/test_predictive_planning_cases.py
python -m pytest --receptor=llm tests/test_reporting_protocol.py
python devtools/devguide_index.py --check
ruff check .
ruff format --check .
```

[Compact outcomes](outcomes.json) · [Source and artifact manifest](manifest.json) ·
[Cleanup](cleanup.json)

Raw results, bibliographies, tests and provider snapshots are retained at
`replays/measurement-value/issue-99/` relative to the shared root. The
owning record is AlloMT #99. Review on new independent observations, changes
in the provider receiving gates or release qualification.
