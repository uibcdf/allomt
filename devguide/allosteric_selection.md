# Joint functional and conformational selection

Use `select_allosteric_candidates` to find compounds that meet a functional
goal and a state-population or kinetic goal at the same exposure. Provide one
pair of positive probe and modulator concentrations per objective, using
different objectives for different exposures.
[AlloMT #9](https://git.uibcdf.org/MolI/allomt/issues/9)

## Specify the exposure

Declare the same receptor construct and comparable biological conditions in
both objectives. Use the construct and conditions identifiers to describe
what makes the measurements comparable. The functional profile carries the
undosed molecular identities and structured concentrations. Use the undosed
compound identifier as the key in `candidates`.

The conformational context records the fixed-dose probe as, for example,
`"probe at 1.0 uM"`. This is the probe identity in the matching functional
`FunctionalDoseComparison.result.assay.probe`. Use the same fixed-dose
intervention identity for each population or kinetic contrast. The joint
objective's `probe_label` and `modulator_label(compound)` expose these
labels. Supply concentrations in one explicit unit before comparison.
[Functional dose profiles](archive/first_scientific_workflow.md#assessing-a-measured-concentration-series) ·
[Conformational design criteria](conformational_selection.md)

```python
from allomt import (
    AllostericCandidateEvidence,
    AllostericDesignObjective,
    select_allosteric_candidates,
)

# The supplied objectives name the same biological context and dose pair.
objective = AllostericDesignObjective(functional_objective, conformational_objective)
report = select_allosteric_candidates(
    {
        compound: AllostericCandidateEvidence(
            functional=assayed_dose_profile,
            conformational=state_design_evidence,
            site_id=assessed_site_id,
            site_poses=compound_pose_report,
        )
    },
    objective=objective,
)
report.selected
```

## Interpret the decisions

The selected compounds meet the full interval requirements of both objectives.
A definite failure at the declared exposure fails the candidate. Missing
observations, bounds that cross a threshold and incompatible reports can
leave a candidate unresolved. The original input reports remain inspectable
alongside their match findings, and each applicable criterion retains the
interval and decision reason. An overall confidence claim requires bounds
with joint coverage across the relevant endpoints and candidates.

Optional pose evidence uses one compound per native `SitePoseEvaluations`
report, with the site declared on the input or the matched assay. The match
uses the candidate and site identifiers. The provider's receptor frame,
assignments and enumeration coverage remain in its report. Supplied affinity
comparisons remain in `ConformationalDesignEvidence` with their own chemistry,
condition and uncertainty findings. The molecular eligibility criteria use
the requested functional and conformational effects.

## Published mGluR2 replay

The assay in Figure 2 supplement 4 measured live-cell calcium responses with
a chimeric G protein. Its BINA and MNI-137 exposures were 1 µM and 15 nM,
respectively. The Table 3 active state occupancy estimates use SiMPull smFRET
with BINA at 10 µM or MNI-137 at 5 µM. The joint objectives use the occupancy
assay preparation and each Table 3 dose, with 1 mM glutamate in both cases.
The calcium record carries point contrasts read approximately from the
published efficacy plot, about +0.36 and −0.23 of the normalized response.
[Primary study](https://doi.org/10.7554/eLife.78982) ·
[Calcium supplement](https://cdn.elifesciences.org/articles/78982/elife-78982-fig2-figsupp4-v2.jpg) ·
[Pinned protocol](validation/mglur2_joint_selection_protocol.json)

Using the earlier illustrative occupancy goal of +0.10, BINA remains
unresolved and MNI-137 fails. The functional record for each compound has
incompatible conditions and lacks measurements at the declared dose pair.
Neither exposure is selected. The analytic controls exercise successful
selection using matched functional, population and dwell-time intervals.
[Execution receipt](validation/mglur2_joint_selection_execution.json)

With AlloMT and SciPy available, execute the offline replay.

```bash
python examples/replay_mglur2_joint_selection.py /path/to/new-report.json
```
