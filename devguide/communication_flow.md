# Which intermediate carries more current?

[Example](../examples/check_communication_flow.py) ·
[Implementation](../src/allomt/communication_flow.py) ·
[Tests](../tests/test_communication_flow.py) ·
[Comparison specified in #82](https://git.uibcdf.org/MolI/allomt/issues/82)

On the same contact network, the highest correlation product can pass
through one residue while a different residue carries more unit current.
This matters when choosing which intermediate to test. A terminal contact
shared by both alternatives cannot distinguish them.

## Reproduce the control

Run from the repository root with NetworkX and NumPy. Add Ackredit
for the bibliography and PytestReceptor for the tests.

```bash
PYTHONPATH=src python -B examples/check_communication_flow.py
PYTHONPATH=src python -B examples/check_communication_flow.py --bibtex
python -B -m pytest --receptor=llm -p no:cacheprovider tests/test_communication_flow.py
```

The five nodes each represent a different residue. Source 0 and target 4
have two paths of equal length. Intermediates 1 and 2 each have two
neighbors. Both alternatives finish with contact 3–4 of weight 0.6.
The constructed correlation matrix includes nonzero values for absent
contacts. Only the five declared contacts enter either calculation.

| Path | First two magnitudes | Full product | Conductance up to 3 | Current through branch | Unit-weight control |
| --- | --- | ---: | ---: | ---: | ---: |
| 0 → 1 → 3 → 4 | 0.9 and 0.3 | 0.162 | 0.225 | 9/19 ≈ 0.473684 | 0.5 |
| 0 → 2 → 3 → 4 | 0.5 and 0.5 | 0.150 | 0.250 | 10/19 ≈ 0.526316 | 0.5 |

The [path search](communication_routes.md) minimizes the sum of negative
log magnitudes. It ranks the route through 1 first. For current, two
contacts of conductance `a` and `b` in series have conductance
`ab / (a + b)`. Each parallel branch takes its fraction of their sum.
The shared edge carries one unit in both models. These fractions apply
to the two separate branches here. In a general network the same current
can pass through several intermediates and their scores need not sum to one.

## Apply the calculation

Supply a [CommunicationModel](../src/allomt/communication.py) with
one representative per group. Specify both endpoints as distinct
representative atom indices on the reference axis. For a different
receptor supply the correspondence through `model.reference_atoms`.
For example, from the repository root with `PYTHONPATH=src:examples` run

```python
import allomt
import networkx as nx
import numpy as np
from check_communication_flow import control

model = control()
flow = allomt.assess_communication_flow(
    model,
    reference=model.receptor,
    source_atom=0,
    target_atom=4,
    graph_backend=nx,
    array_backend=np,
    min_abs_correlation=0.0,
)
if flow.connected:
    print(flow.edge_currents[3, 4], flow.intermediate_currents[2])
    print(flow.max_balance_error)
```

The result keeps both receptors, the reference-to-model atom map,
provenance, threshold, endpoints, source component and signed contact
observations. The [same eligibility rule](decision_boundaries.md#path-order-and-correlation-type)
applies to flow, paths and violin communities. A finite nonzero magnitude
equal to the cutoff passes. Paired NaNs denote an undefined correlation.

- `edge_currents` maps assessed reference pairs in ascending order to
  absolute current. The per-contact `currents` tuple holds `None` for
  excluded edges and for eligible edges outside the source component.
- `intermediate_currents` gives half the sum of incident magnitudes at
  each internal node. A connected dead end can have zero current.
- If the target is unreachable, `connected` is false and the currents,
  both mappings and the balance diagnostic are `None`. Keep this outcome
  visible when comparing coverage across conditions.

## Calculation and checks

We use the absolute contact correlations and the single-pair edge
current from [Botello-Smith and Luo (2019), Eq. 2](https://doi.org/10.1021/acs.jctc.8b01197)
([author copy, pp. 2118–2119](https://research.westernu.edu/files/luo-lab/files/botello-smith-2019-j-chem-theory-comput.pdf)).
NetworkX finds the source component. For a connected pair, NumPy solves
the weighted Laplacian with the target potential fixed to zero and one
unit injected at the source. Scaling all conductances by their maximum
leaves the currents unchanged. The absolute current on each edge equals
its scaled conductance times its absolute potential difference.
Only potential differences matter, so grounding gives the same currents
as the pseudoinverse on this component. The operation evaluates all its
eligible contacts without enumerating or ranking paths.

The dense solve needs quadratic storage and cubic time in component
size. Use it on small networks. A singular solve can raise a backend
error. Nonfinite currents or a maximum absolute node imbalance above
10⁻⁹ units raise `ArithmeticError`. A small residual checks conservation.
Closely ranked magnitudes still require sensitivity checks.

| Additional control | Expected and observed |
| --- | --- |
| Direct edge in parallel with two edges in series, all unit weights | The direct edge carries 2/3 and the intermediate carries 1/3. The test checks the grounded matrix and injection explicitly. |
| Add 1–2 and 2–4 to connect the branches | All seven currents for each of ten pairs agree with a full Laplacian pseudoinverse within relative tolerance 10⁻¹² and absolute tolerance 10⁻¹⁴. |
| Reverse source and target, reorder the axis, change model group numbers and flip signs at 1 | Mapped magnitudes agree. Signed observations retain the change. |
| Cutoff 0.5 | Contact 1–3 drops out. Contact 0–1 carries zero. The two 0.5 contacts remain. |
| Zero and undefined contacts, remote component, isolated source and tiny conductance | Omitted edges remain identifiable. A single edge of weight 10⁻³¹⁵ carries one unit. A disconnected pair skips the solve. |
| Invalid endpoints, correspondence, provenance, threshold or solver output | Reject the calculation. No completed solve is credited for a failure. |

On 29 December 2026 the 16 tests passed locally on CPython 3.14.10
with NetworkX 3.7, NumPy 2.5.5 and Ackredit `0.12.2+6.g7b4814d`.
The [credit checks](scientific_credit.md#which-references-appear)
include a joint session, separate result bibliographies and a JSON
round trip. The control requires no trajectory, simulation or GPU.

## What remains open

The [DL121 DHFR comparison](dhfr_communication.md) tested fixed nominees
against published light–dark growth measurements. Weighted current
trailed unit current in the primary setting. Two simpler controls had
incomplete coverage.

The example checks a difference between methods. The input is synthetic.
Current cannot establish causal transmission, simultaneous contacts,
the direction in time or the sign of modulation. In the
[Abl development cases](ensemble_site_relay_panel.md) the shared edge
already matched all four resolved outcomes.

For an independent test, specify a remote observable that could distinguish
the branches without deriving the label from the scored contacts. Freeze
the endpoints, alternatives, contact rule, baseline scores, replicate
split and minimum useful gain before examining those observations.
Compare the two methods and masks with proximity, degree and the shared
edge at matched coverage. Report ties and unresolved pairs.
[Audit proposal](CAPABILITY_AUDIT.md#proposed-work-order)
