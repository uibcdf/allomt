# Three questions to try in AlloMT

Run these examples with Python 3.14 from a checked-out source tree.
The fixtures are versioned and the runs need neither network access
nor simulations. Use the shared development profile or equivalent
environments with SciPy for paired function, NetworkX for routes and
Ackredit when generating optional bibliographies. The experiment
choice example uses the standard library.

Set `source` to the checkout directory and `output` to an owned
scratch directory. The commands work from a directory outside the
checkout. An absolute source path selects the source build.
The installation evidence is recorded separately.
[Package admission](ADMISSION.md)

```bash
source=$PWD
output=$(mktemp -d)
export PYTHONPATH="$source/src"
cd "$output"
```

## Does an intervention change agonist-driven function?

Run the published NTSR1 paired comparison. Read the two contexts,
the candidate decision and `net_modulation`. The assay reports a
mini-Gq reduction in the measured contrast, an unresolved mini-Go
criterion and a missing intervention-only arm. For a contrast that
subtracts intervention-only activity, the included analytical control
gives 6 signal units while the comparison at fixed probe gives 9.
[Measurement and control protocol](archive/first_scientific_workflow.md#independent-ntsr1-mini-g-replay)

```bash
python -B "$source/examples/replay_ntsr1_paired_functional.py" "$output/paired.json"
```

## Do frequent contacts support a full route in the same frames?

The two constructed frame panels have four edges at occupancy 0.5.
In one panel, a full route exists in every frame. In the other, the
edges never coexist as a full route. The mask outputs show the
alternative path that survives in the graph. These controls distinguish
graph ranking and same-frame support.
[Route workflow](communication_routes.md)

```bash
python -B "$source/examples/check_communication_routes.py" > "$output/routes.txt"
python -B "$source/examples/check_communication_routes.py" --bibtex > "$output/routes.bib"
```

## Which measurement distinguishes the proposed mechanisms?

Compare coverage with expected information on a constructed set of
hypotheses. Coverage chooses `steady_panel` and expected information
chooses `resolved_time`. The report retains the prior, possible
outcomes and selected measurement. The probabilities are inputs to
the example.
[Experiment-choice workflow](predictive_planning.md#discriminating-the-next-measurement)

```bash
python -B -S "$source/examples/plan_mechanism_measurement.py" > "$output/choice.json"
python -B "$source/examples/plan_mechanism_measurement.py" --bibtex > "$output/choice.bib"
```

Review the three outputs and remove the temporary directory when done.
[Scientific credit](scientific_credit.md) · [Cookbook](COOKBOOK.md)
