# Ecosystem and ownership

This map records the repository review used to start AlloMT and the R03 ownership
clarifications on 2026-11-15. [The responsibility matrix](COMPONENT_RESPONSIBILITIES.md)
is the detailed coordination route for the accepted objectives.
It guides reuse; it does not certify installed compatibility. The central
[suite registry](https://github.com/uibcdf/molsyssuite/blob/main/suite.toml)
owns current membership and applicability. Each provider owns its actual public
contracts, implementation and qualification.

## Platform and scientific components

| Repository | Responsibility relevant to AlloMT |
| --- | --- |
| [MolI](https://github.com/uibcdf/moli) | Platform architecture and contracts between platform components. MolSysSuite has delegated governance of its members. |
| [MolSysSuite](https://github.com/uibcdf/molsyssuite) | Shared engineering/modeling rules, member registry, official starter, guide inventories and coordinated adoption. |
| [MolSysMT](https://github.com/uibcdf/molsysmt) | Molecular systems, topology/chemical-state/structure boundaries, selection, identity maps, structural analysis and interoperability. |
| [MolSysViewer](https://github.com/uibcdf/molsysviewer) | Molecular visualization and supported scientific add-on integration; presentation does not own AlloMT's scientific results. |
| [TopoMT](https://github.com/uibcdf/topomt) | Molecular topography, pockets, surfaces and interfaces, including cryptic-pocket detection across conformations. AlloMT consumes these results for allosteric assessment. Actual supported profiles retain their own qualification. |
| [BindingMT](https://github.com/uibcdf/bindingmt) | Binding modeling and characterization. Docking and initial interface profiles exist; broader complex prediction/refinement and free-energy directions have separate qualification. |
| [PharmacophoreMT](https://github.com/uibcdf/pharmacophoremt) | Pharmacophore features/shapes, model construction, comparison and screening through its implemented profiles. |
| [ElastNetMT](https://github.com/uibcdf/elastnetmt) | Elastic-network numerical modeling. Preserve its actual normalization, units, supported modes and backend boundaries. |
| [LandscapeMT](https://github.com/uibcdf/landscapemt) | New provider direction for conformational exploration, FEL/state/kinetic analysis and ensemble inference. Coordinate boundaries with TopoMT, BindingMT, ElastNetMT and AlloMT; preview/scope does not establish a working public API. |
| [PeptideMT](https://github.com/uibcdf/peptidemt) | Peptide design and functional evaluation. Retain candidate occurrence identity, original outcomes, provider scope and model limitations. |
| [Sabueso](https://github.com/uibcdf/sabueso) | Scientific knowledge under direct MolI governance; neither a suite member nor AlloMT's execution engine. |
| [MolSysSketcher](https://github.com/uibcdf/molsyssketcher) | Reusable molecular 2D representations and interaction-diagram direction. Bounded TypeScript/document/SVG foundations exist; suite admission is tracked in [MolSysSuite #199](https://github.com/uibcdf/molsyssuite/issues/199). |
| [ViableMT](https://github.com/uibcdf/viablemt) | Conceptual ADMET/developability direction. The reviewed repository supplies a README, not an implemented provider API. |

AlloMT owns the allostery-specific scientific layer and develops it across broad
conceptual approaches/applications. Accepted scientific objectives can depend on
operations owned elsewhere. Integration interest does not create a dependency,
an adapter, a received provider API or a second implementation of provider work.

## Aurora A and TPX2

The [peptide comparison](aurora_a_partner.md) exercised the following
public operations on 26 December 2026. AlloMT chose the reporter, control
pairs, contrasts and decision rule. Only the first three rows enter the
[coordinate replay](../examples/_aurora_a_partner.py). The [receipt](validation/aurora_a_partner_execution.json)
identifies the source snapshots and records the separate checks.

| Provider | Operation and result | What to reuse |
| --- | --- | --- |
| MolSysMT | `convert`, `get` and `structure.get_distances` identified the frame, 261 common receptor nodes and 29 TPX2 nodes. PyUnitWizard converted distances to angstroms. | Map by chain, residue and atom identity before comparing node positions. In 1OL7, label chain B is ADP. In 1OL5, B is the peptide. |
| BindingMT | `calculate_interface_contacts` found 487 heavy-atom pairs at 4.5 Å. We kept the counts by residue pair. | Exclude direct contacts independently of the elastic model. No energy evaluation was requested. |
| ElastNetMT | `GaussianNetworkModel`, `get_relative_fluctuations`, `get_fluctuations` and `reduce` compared the isolated kinase, stronger receptor springs and mobile peptide. | Keep the receptor reference constant. Compare pair fluctuations before interpreting a raw diagonal. |
| Sabueso | `get_tile` read the deposited RCSB inventories. Both kinase constructs map to O14965 residues 122–403. The peptide maps to Q9ULW0 residues 1–43. | Check entry revision, construct and coverage. Its [AURKA–TPX2 prediction example](https://git.uibcdf.org/MolI/sabueso/src/commit/c75be3c192bcb3e2682813fc16fe95f311549909/devguide/evidence/prediction_confidence_receiving_20261211.md) has separate token and confidence axes. It supplied no experimental coordinates here. |
| PharmacophoreMT | `modeler.get_features` mapped all 238 included-volume points to their source atoms. The aromatic-ring request required complete connectivity. | Use the geometric inventory as an atom map only. The [prepared control](../examples/site_to_pharmacophore.py) verified two chemical hypotheses and one matched pose separately. |
| MolSysViewer | `new_view` and `view.regions.add` preserved the peptide and the two reporter selections in Python. | Reuse the same system for inspection. Rendering and interaction require separate verification. |

### Inspect the mapped selections

Use the [pinned structure](shared_development_data.md) in the recorded
development environment. The expected region sizes are 238, 2 and 2.
Run `view.show()` in a notebook to inspect them and `view.close()` when
finished. These steps are optional for the scientific comparison.

```python
from pathlib import Path

import molsysmt as msm
import molsysviewer as msv
from pharmacophoremt.modeler import get_features

path = Path("/fast_data_2/MolI/allomt/local_data/structures/1OL5.cif")
system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
indices = msm.select(system, selection="chain_id=='B'")
inventory = get_features(
    system,
    selection=indices,
    structure_index=0,
    chemical_state=0,
    features=["included volume"],
)
assert [feature["atom_indices"][0] for feature in inventory["features"]] == list(
    indices
)

view = msv.new_view(system, structure_indices=0)
for name, selection, color in [
    ("TPX2", "chain_id=='B'", "teal"),
    (
        "reporter",
        "chain_id=='A' and group_id in ['225','284'] and atom_name=='CA'",
        "orange",
    ),
    (
        "pilot",
        "chain_id=='A' and group_id in ['224','283'] and atom_name=='CA'",
        "purple",
    ),
]:
    region = view.regions.add(selection=selection, tag=name, representation="spacefill")
    region.set_color(color)
    print(name, len(region.atom_indices))
```

The two primary atom indices are 856 and 1321. The pilot uses 847 and
1315. These are zero-based positions in the full 1OL5 source. Loading
a subset first may change the indices.

A request for `features=["aromatic ring"]` on the same input raised
`StructuralInconsistencyError` because the chemical graph was incomplete.
Only the N atom of Leu22 is present. Glu36 lacks its side chain beyond
CB. Treating 7–21 or 30–35 as complete standalone peptides would also
require a terminal OXT absent at both cuts. We retained the original
coordinates without inventing ends or chemical states. Use
`bindingmt.build_interface_pharmacophore` only after characterizing
supported native interactions on a prepared system. A distance list
alone cannot supply that input.

### Check the deposited identity online

The following Sabueso call contacts RCSB. Check the revisions against
the recorded IDs before reusing the conclusions. The [offline replay](aurora_a_partner.md#checks-and-reproduction)
has no network dependency.

```python
import sabueso

for code in ("1OL7", "1OL5"):
    entry = sabueso.get_tile("pdb_id:" + code).to_dict()
    inventory = entry["inventory"]
    print(code, inventory["revision"], inventory["status"])
    for entity in inventory["entities"]:
        if entity["kind"] == "polymer":
            print(entity["uniprot_ids"], entity["alignments"])
```

## MBP probe geometry

The [label comparison](mbp_labels.md) uses MolSysMT `convert` and
`get` for the two MBP systems. Its [coordinate replay](../examples/_mbp_labels.py)
uses `structure.get_vectors` for the attachment frames and
`structure.get_distances` for the probe and receptor coordinates
in the same frame. PyUnitWizard supplies explicit length conversions.
The earlier [BindingMT contacts and ElastNetMT projections](mbp_probe.md)
enter through the committed comparison from #46.

BindingMT rigid-body trials concern partner poses. PharmacophoreMT
included-volume features locate source atoms. Neither operation describes
how likely an attached metal is to occupy a position. The angular grid
and uniform weights here are assumptions specific to this MBP study.
The [receipt](validation/mbp_labels_execution.json) records the providers
used for the source check. The portable replay and the AlloMT package
gain no new dependencies.

## SthK reporter clearance

The [SthK source check](../examples/_sthk.py) uses MolSysMT for
author positions, alternate locations and distances. It reuses the
[partner helpers](../examples/_partner_mechanics.py) for BindingMT
contacts and ElastNetMT network edges. AlloMT checks whether these
edges reach either end of each proposed reporter and whether symmetry
or missing residues limit the conclusion. The [portable screen](sthk.md)
runs without these providers or any response measurements.

## Remote distance comparisons

The [HiSiaP and SBD2 calculation](../examples/_remote_reporters.py)
uses the same providers to verify ligand identities, contacts and
network edges. It reuses the [MBP matcher](../examples/_mbp_maltose.py)
with consecutive indices and restores author positions in the results.
ElastNetMT supplies the mode projections for each network. AlloMT
checks whether the responses exceed the matched median and whether
an observation could support the required gain under both cutoffs.
[Reproduction](remote_reporters.md#reproduction)

For the [receptor response comparison](ligand_response.md), ElastNetMT
supplies the relaxed stiffness through `reduce` and the response blocks
through `get_covariance`. AlloMT compares the three models on the same
receptor axis and checks the projected responses against the original
distance variances. The [coordinate calculation](../examples/_ligand_response.py)
uses the same contacts and the same protein and ligand selections.

## Support and developer tools

| Provider | Responsibility and integration boundary |
| --- | --- |
| [SMonitor](https://github.com/uibcdf/smonitor) | Catalogued diagnostics and scoped capture; preserve application configuration. Diagnostics are distinct from scientific results. |
| [ArgDigest](https://github.com/uibcdf/argdigest) | Public argument contracts, validation and normalization; keep heavy provider imports lazy. |
| [DepDigest](https://github.com/uibcdf/depdigest) | Declared dependencies, optional-route guards and installer hints. Availability does not prove compatible execution. |
| [PyUnitWizard](https://github.com/uibcdf/pyunitwizard) | Shared physical-quantity policy and explicit conversions; preserve the application's active policy. |
| [Ackredit](https://github.com/uibcdf/ackredit) | [Method and data credit](scientific_credit.md) uses application-owned captures. DepDigest checks availability on request. SMonitor reports recording failures. |
| [Recorda](https://github.com/uibcdf/recorda) | Experimental semantic execution recording under direct MolI governance. It is not introduced as a scaffold dependency or integration. |
| [PytestReceptor](https://github.com/uibcdf/pytest-receptor) | Test reporting; preserve actual collection, test results and native exit status. The starter pins a published tool version. |
| [GHRunReceptor](https://github.com/uibcdf/gh-run-receptor) | Read-only CI capture/inspection. Native GitHub run, attempt, job and executed-step outcomes determine the claim. |

The registered root guides are canonical synchronized copies. Consult the
relevant guide before introducing or changing an integration; guide receipt alone
does not mean that its provider is a runtime dependency. Do not edit consumer
copies. Guide ownership and delivery follow MolSysSuite's registered synchronizer.

## Issue ownership

Use `uibcdf/allomt#N` for AlloMT's code and scientific contracts,
`uibcdf/molsyssuite#N` for shared member rules/admission, and the provider's own
issue for a provider limitation. Link the consumer and provider work in both
directions. Changes to inter-platform contracts belong to MolI. Use stable
repository/issue identities in maintained prose rather than sibling paths.
