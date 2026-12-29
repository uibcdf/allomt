# Equilibrium allosteric coupling

The first P03 operation quantifies how occupation of one site changes the
equilibrium affinity of a second ligand on the same target. AlloMT composes and
interprets conditional binding observations. BindingMT owns calculation and
prediction of the underlying binding free energies. General state and kinetic
inference remains with LandscapeMT.
[P03 objective](PROPOSED_EXTENSIONS.md#p03--quantitative-energetic-and-kinetic-coupling) ·
[Component responsibilities](COMPONENT_RESPONSIBILITIES.md#accepted-p01p10-with-shared-responsibilities)

To predict a binding ratio from ligand-free populations and relative
state preferences, see the [ensemble model](ensemble_linkage.md).
A measured cycle can test that prediction if its data were held out.
To compare two cycles with a third site vacant and occupied, use
[three-site linkage](three_site_linkage.md) with site-resolved weights.

## Input and result contract

For a probe \(A\) and modulator \(B\), supply binding to the receptor with the
partner site vacant and fully occupied. Use one declared target, conditions,
absolute temperature and thermodynamic standard state. The two observations
of one path use the same endpoint. Each endpoint and its source are explicit.
Convert other units at the input boundary with PyUnitWizard. The cycle
accepts canonical records in mol/L for equilibrium dissociation constants,
kJ/mol for standard binding free energies and K for temperature.

For each path, the coupling free energy is occupied minus vacant binding free
energy. From dissociation constants it is \(RT\ln(K_{\mathrm{occupied}} /
K_{\mathrm{vacant}})\). A negative result favors binding. When both paths are
available, the residual is the probe coupling minus the reciprocal modulator
coupling. An equilibrium cycle with compatible estimates has a residual of
zero within its declared uncertainty and tolerance. Reciprocal values composed
from a shared fit carry that dependence in their provenance.
[Thermodynamic linkage definition](https://pmc.ncbi.nlm.nih.gov/articles/PMC2574622/) ·
[CODATA molar gas constant](https://physics.nist.gov/cuu/pdf/wallet_2022.pdf) ·
[Method and measurement credit](scientific_credit.md)

For two Kd paths, the residual uses the logarithm of the ratio of the
two binding ratios. Both cross products are exact for the supplied binary
inputs. This avoids subtracting independently rounded energies, which can
give a different answer at a zero tolerance. Equal ratios give zero even
when the two vacant affinities differ by orders of magnitude. The residual
can retain a difference smaller than the precision of the reported path
energies. [Numerical controls](decision_boundaries.md#reciprocal-binding)

Supply jointly enclosing bounds for direction and closure decisions. Use
the lowest numerators and highest denominators for the lower Kd result
and the reverse for the upper result. Energy differences use the
corresponding interval subtraction. Set practical
decision margins with explicit kJ/mol units. Point estimates remain available
with unresolved decisions when bounds are unavailable. Missing observations
retain the available path and produce a missing-path result. An out-of-tolerance
residual retains both paths and records the inconsistency.

```python
from allomt import (
    BindingCycleContext,
    ConditionalBinding,
    ThermodynamicQuantity,
    assess_thermodynamic_coupling,
)

conditions = BindingCycleContext(
    target="declared receptor construct",
    conditions="matched buffer and equilibrium binding model",
    temperature=ThermodynamicQuantity(298.15, "K"),
    standard_state="1 mol/L concentration standard",
)
observations = [
    ConditionalBinding(
        conditions,
        "probe",
        None,
        "dissociation_constant",
        ThermodynamicQuantity(8e-9, "mol/L", (7e-9, 9e-9)),
        "probe affinity with the modulator site vacant",
    ),
    ConditionalBinding(
        conditions,
        "probe",
        "modulator",
        "dissociation_constant",
        ThermodynamicQuantity(2e-9, "mol/L", (1e-9, 3e-9)),
        "probe affinity with the modulator site occupied",
    ),
]
result = assess_thermodynamic_coupling(
    conditions,
    probe="probe",
    modulator="modulator",
    observations=observations,
)
result.probe_path.coupling_free_energy
```

The API rejects incompatible target, conditions, temperature, standard state,
ligand occupancy and endpoint declarations. Potency, docking score, mechanical
response and signaling each have their own interpretation outside this
equilibrium binding contract.
[Analytic controls](../tests/test_thermodynamic_coupling.py)

## Published M4 example

The replay uses the human wild-type M4 radioligand binding fit for LY2033298
with acetylcholine and iperoxo from Table 1 of Vuckovic, Wang, Pham et al. The
source reports room temperature. A declared 298.15 K reference expresses the
reported affinity ratios as energies. The ternary fit reconstructs the
occupied dissociation constant by dividing the vacant estimate by the fitted
cooperativity factor. One direction is evaluated per probe and reciprocal
closure is recorded as a missing path.
[Primary source](https://doi.org/10.7554/eLife.83477) ·
[Pinned replay protocol](validation/m4_thermodynamic_protocol.json)

| Probe | Fitted affinity increase | Coupling at the reference temperature, kJ/mol | Propagated interval, kJ/mol |
| --- | ---: | ---: | ---: |
| Acetylcholine | 389.0-fold | −14.78 | [−21.55, −8.01] |
| Iperoxo | 72.4-fold | −10.62 | [−17.39, −3.85] |

The example uses simultaneous intervals for the four source parameters and
retains the fitted cooperativity and conditional input estimates. Interval
arithmetic is conservative where the occupied and vacant estimates share a
baseline. The inference applies to the fitted binding equilibrium in the
reported context. The companion M4 readout has its own functional assay and
uncertainty.
[M4 functional decision](archive/first_scientific_workflow.md#replaying-an-m4-site-deposited-pose-and-functional-decision)

With AlloMT, SciPy and PyUnitWizard available, run the following command using
the versioned parameter summaries.

```bash
python /path/to/allomt/examples/replay_m4_thermodynamic_coupling.py /path/to/new-report.json
```

The installed wheel reproduced both energies and intervals on Linux with
Python 3.14. The report was byte-identical under a session policy using
millikelvin and kcal/mol. The receipt preserves the tested wheel, publication
and report digests, along with the 176-test installed run.
[Installed replay evidence](validation/m4_thermodynamic_execution.json)

## Published Aurora A example with both paths

Figure 2c of Ruff, Muretta, Thompson et al. reports equilibrium dissociation
constants from steady-state FRET titrations of ADP and a TPX2 peptide, each
with the other site vacant or its ligand pre-bound. The replay uses the four
unphosphorylated measurements for the same fluorescent human Aurora A kinase
domain at the reported 22 °C (295.15 K). Each path uses its own pair of fitted
affinities.
[Primary source and methods](https://cdn.elifesciences.org/articles/32766/elife-32766-v2.pdf) ·
[Figure 2](https://doi.org/10.7554/eLife.32766.006)

The versioned protocol gives the published image digest and the pixel rows used
to read the means and the error bar caps. The source reports three replicates
and one standard deviation around each mean. The replay widens each plotted
interval by one pixel at either end. The intervals below describe sensitivity
to the plotted spread and reading allowance, without a confidence level.
[Pinned replay protocol](validation/aurora_a_thermodynamic_protocol.json)

| Binding path | Vacant partner site, Kd | Occupied partner site, Kd | Coupling, kJ/mol | Sensitivity range, kJ/mol |
| --- | ---: | ---: | ---: | ---: |
| ADP with and without TPX2 | 16.2 µM | 5.14 µM | −2.81 | [−3.79, −1.69] |
| TPX2 with and without ADP | 1,960 nM | 398 nM | −3.91 | [−6.30, −2.13] |

Both paths favor stronger binding across their supplied intervals. The cycle
residual is approximately +1.10 kJ/mol (ADP path minus TPX2 path). Its
sensitivity range spans zero, from −1.66 to +4.61 kJ/mol. AlloMT reports
closure as `unresolved` at its default zero tolerance.

Run the example with AlloMT and PyUnitWizard installed. It reads the versioned
pixel coordinates locally and writes the digitized affinities, canonical
inputs and complete cycle result to a new JSON file.

```bash
python /path/to/allomt/examples/replay_aurora_a_thermodynamic_coupling.py /path/to/new-report.json
```

The installed wheel reproduced both paths and the residual on Linux with
Python 3.14. An independent calculation agreed with the reported values and
bounds. The replay produced identical bytes under a session policy using
millikelvin and kcal/mol. Omitting the occupied TPX2 measurement preserved
the ADP path and returned `missing_path` for closure. The receipt records
the tested wheel, source and report digests and the 176-test installed run.
[Installed replay evidence](validation/aurora_a_thermodynamic_execution.json)
