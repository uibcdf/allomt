# R20 execution receipt

AlloMT #97, 2027-01-01. [Case contracts and results](../../evidence_calibration.md)

The shared `MolI_dev@3.14` profile ran 127 selected tests, including nine R20
cases. The PKA, LacI, DHFR and assembly examples executed. The assembly control
also ran with Python site initialization disabled. Ruff lint and format,
the reporting test and generated index checks cover repository receiving.
Real Ackredit runs verify execution-specific credit. Numerical science uses
bounded serial CPU work with one native thread, 4 GiB address space, niceness
17 and a 60-second timeout. The full suite and hosted CI have separate gates.

## Reproduce the cases

Use the [shared data root](../../shared_development_data.md) as `inputs` and
an owned scratch directory as `output`. Set `PYTHONPATH=src:examples` and the
existing pytest-receptor location when the profile needs it. Current hashes
for LacI and DHFR are carried in the results. The PKA case verifies all 12
table hashes in the [R19 manifest](../nmr_functional_validation/pka-inputs.json).
The old PKA files, the DHFR structure and the LacI assay table were reused.

```bash
python examples/compare_pka_cluster_stability.py \
  --inputs "$inputs/references/pka_nmr/tables" \
  --output "$output/pka.json" --bibtex "$output/pka.bib"
python examples/compare_laci_categorical_forecasts.py \
  --table "$inputs/references/independent_allostery/laci-compiled.csv" \
  --output "$output/laci.json" --bibtex "$output/laci.bib"
python examples/compare_dhfr_route_pairs.py \
  --structure "$inputs/structures/1RX2.pdb" --uniform-contact-control \
  --output "$output/dhfr.json" --bibtex "$output/dhfr.bib"
python -B -S examples/check_assembly_redistribution.py --output "$output/assembly.json"
ALLOMT_MILESTONE_DATA="$inputs" python -m pytest --receptor=llm \
  tests/test_evidence_calibration.py tests/test_nmr_functional_validation.py \
  tests/test_nmr_model_discrimination.py tests/test_mechanism_planning.py \
  tests/test_communication.py tests/test_communication_flow.py \
  tests/test_assembly_function.py tests/test_method_credit.py \
  tests/test_predictive_planning_cases.py
python -m pytest --receptor=llm tests/test_reporting_protocol.py
python devtools/devguide_index.py --check
ruff check .
ruff format --check .
```

[Compact outcomes](outcomes.json) · [Provider state](providers.json) ·
[Source and artifact hashes](manifest.json) · [Cleanup](cleanup.json)

The raw artifacts and bibliographies are under
`replays/evidence-calibration/issue-97/` relative to the shared root.
Owner is AlloMT #97. Review on new PKA assignment evidence, matched functional
data, a provider receiving change or release qualification. Dataset, method
and software roles remain separate.
