# State-dependent pocket selection

Use `select_ensemble_sites` when the design goal requires a pocket in a
particular conformational condition and requires geometric support for its
allosteric route to a functional region. All candidates share an
`EnsembleRouteComparison` so the weights, receptor frame axes and contact
definition are fixed across decisions. Each candidate supplies a declared
pocket observation rule, native provider observations and a route family.

An objective has absolute or condition-minus-comparator thresholds for
pocket accessibility and for the fraction of frames where a pocket and route
coexist. Each criterion is evaluated against bounds on the full weighted
sample. The result retains the observed-only value, bounds, per-condition
observation coverage and decision reason. Insufficient observations can leave
a criterion unresolved. Removing the simultaneous criteria gives an
accessibility-only control on the same inputs.

Route and site counts accumulate the supplied floating-point weights in
exact integer units before converting totals and fractions back to floats.
This keeps small missing weights in the bounds regardless of frame order.
Support and coverage comparisons allow a relative rounding error of twice
machine epsilon. For a difference of fractions, the threshold check also
allows two units in the last place of the larger input upper bound to
account for cancellation. Zero and complete support remain strict. If an
interior fraction would round to zero or one, it uses the closest interior
float so that a missing frame cannot give full coverage.
These numerical limits apply to ensemble
comparisons only. Specify scientific margins in the objective itself.

For a selected site, the handoff lists supplied pocket footprints in the
preferred condition where the two observations coexist and the frame has
positive weight. The caller chooses a source and original frame from that
list. `capture_ensemble_site_features` passes the same prepared receptor's
atom indices, frame index and chemical state to PharmacophoreMT.
`generate_site_pharmacophores` checks the returned interaction participants
against those atoms and the provider's source features. TopoMT detects
pockets. PharmacophoreMT generates hypotheses. BindingMT owns affinity and
binding-energy methods.

Use the resulting `SitePharmacophores.receptor` to identify the source and
original frame for `evaluate_site_poses`. Each ligand pose carries its own
structure index and chemical state. For `select_allosteric_candidates`,
match the compound and `SitePharmacophores.site_id`, the scientific site
shared across observations. The provider's frame-specific pocket key
remains available on `features.footprint.pocket_id`. A matching pose
supplies supporting evidence. Eligibility still requires functional and
conformational evidence.

## PTP1B replay

Wiesmann et al. deposited the PTP1B allosteric inhibitor structures used
here. Keedy et al. discuss the BB site and the WPD-loop structural contrast
between 1SUG and 1T49.
[Wiesmann et al.](https://doi.org/10.1038/nsmb803) ·
[Keedy et al.](https://doi.org/10.7554/eLife.36307)

Use chain A of [1SUG](https://www.rcsb.org/structure/1SUG) (apo),
[1T49](https://www.rcsb.org/structure/1T49) (BB2), and
[1T4J](https://www.rcsb.org/structure/1T4J) (BB3), with one unit-weight
deposited frame per condition. The example pins the PDB bytes. Each
receptor is detected separately with TopoMT native fpocket4, after removing
the ligand and other non-protein atoms. For BB3, complete the terminal
oxygen of Met282 with MolSysMT and apply the declared peptide template
before detection and modeling. The replay verifies atom identity and
exact numerical equality of the coordinates for the 2,304 deposited
protein atoms.

The known BB2 ligand's heavy atoms within 4.5 Å of receptor heavy atoms
define the reference contact residues. The candidate is available if a
single detected pocket includes at least 70% of those residues. The two
pinned paths go from Asn193 in the mapped footprint to Asp181 of the WPD
loop. They use nonconsecutive Cα neighbors within 8 Å. Both routes were
nominated from BB2 contacts and evaluated at the same cutoff in apo and
BB3. The design objective requires complete observed BB3 accessibility and
joint support, plus a full positive difference from apo. The control
withholds the BB3 contact observation, keeping the detector results fixed.

Run the [replay](../examples/replay_ptp1b_ensemble_sites.py) in the shared
development environment with MolSysMT, TopoMT and PharmacophoreMT available:

```bash
allomt_data_root=/fast_data_2/MolI/allomt/local_data
PYTHONDONTWRITEBYTECODE=1 python examples/replay_ptp1b_ensemble_sites.py \
    --structures "$allomt_data_root/structures" \
    --output /path/to/replay-output
```

The source reads uppercase PDB filenames, which can be downloaded from
`https://files.rcsb.org/download/<PDB>.pdb`. The output includes a JSON
report and the native PharmacophoreMT hypothesis files, each checked by
loading it back and comparing receptor participant metadata.

| Condition | Detected candidate | BB2 footprint overlap | Pocket available |
| --- | --- | ---: | --- |
| Apo | POC-19 | 5 / 14 | No |
| BB2 | POC-17 | 11 / 14 | Yes |
| BB3 | POC-17 | 10 / 14 | Yes |

Both objectives selected the BB3 pocket. The apo structure supported one
of the two paths and had zero joint support at the declared pocket
threshold. Withholding the BB3 route observation left its accessibility
result intact and widened its joint support to `[0, 1]`, leaving the joint
decision unresolved. PharmacophoreMT used the 46 native pocket atoms on
the BB3 frame and produced four hypotheses from two aromatic rings.

Two runs from the same Git archive reproduced identical reports and
native hypothesis files. The shared output directory relative to the data
root is `replays/ptp1b-ensemble-site-selection/b87ace5/`. Check its
`SHA256SUMS` from the data root.
[Execution receipt](validation/ptp1b_ensemble_site_selection_execution.json)

This retrospective replay uses a known ligand footprint and selected
crystal structures. Its contact thresholds and criteria are illustrative.
The geometric paths describe contact continuity and provide hypotheses
about coupling. Its conclusions apply to the declared structures and
contact definition. Equilibrium populations, causal coupling and binding
affinity require their corresponding observations.
