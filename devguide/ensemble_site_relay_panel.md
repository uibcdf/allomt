# Complete-route and shared-relay comparison

Use `evaluate_ensemble_site_relay_panel` when a structural hypothesis has
complete paths and a simpler, declared common edge. A single direct edge can
form a `RouteFamily`. Its two nodes must belong to an adjacent edge in every
complete path. The two route criteria use the same occupancy evidence,
objective, frame weights and receptor identities.

The output includes three decisions for each reference: accessibility,
accessibility with the edge alone and accessibility with a complete route.
The paired route summary reports new matches, disagreements and missing calls.
Use `accessible_summary` to compare methods where the accessibility baseline
meets the objective. The `groups` summaries retain the reference cohorts.
Unresolved references stay visible and are outside the agreement denominator.

## Abl replay and controlled changes

Use the [occupied Abl protocol](occupied_site_routes.md), including the two
paths nominated in 2FO0 and their common Lys486–Lys527 terminal proximity.
Each of the five original deposits corroborates pocket occupancy. The direct
edge and the complete-route objective both agree with all four resolved
structural references, giving identical outcomes on the five deposits.
Accessibility alone agrees with two of the four resolved cases. The 3MSS
fragment lacks a modeled terminal endpoint, leaving both route decisions
unresolved.

The contact controls start from the deposited 3K5V frame. They preserve its
ligand observation, receptor context and relay observation. The frozen
operations alter only the supplied route evidence.

| Control | Accessibility | Relay | Complete route |
| --- | --- | --- | --- |
| Remove the origin edge of the first path | Meets | Meets | Meets via the second path |
| Remove the origin edges of both paths | Meets | Meets | Fails with support `[0, 0]` |
| Withhold the origin atom in the route observations | Meets | Meets | Unresolved with support `[0, 1]` |

For the third control, the unmodified frame supplies a resolved eligible
reference. Removing observations from the input leaves that reference
intact. The complete route makes two definite calls among the three control
references and agrees with both. The relay calls all three and agrees with
two. The complete route resolves one disagreement when the upstream
contacts are known. The relay can still make a call when those observations
are withheld.

The original deposits establish the observed agreement with a single shared
edge. The controlled changes exercise the value and observation cost of
requiring upstream support. Their scope is the supplied contact graph.

## Replay

Use the development environment and the shared AlloMT data with the original
Abl structure pins. The command writes a new report.

```bash
allomt_data_root=/fast_data_2/MolI/allomt/local_data
(cd "$allomt_data_root" && sha256sum --check structures/occupied-site-routes.SHA256SUMS)
PYTHONDONTWRITEBYTECODE=1 python examples/replay_ensemble_site_relay_panel.py \
    --structures "$allomt_data_root/structures" \
    --output /path/to/replay-output.json
```

[Control protocol](validation/ensemble_site_relay_panel_protocol.json) ·
[Replay](../examples/replay_ensemble_site_relay_panel.py) ·
[AlloMT #25](https://git.uibcdf.org/MolI/allomt/issues/25)

The report and checksum manifest are under
`replays/ensemble-site-relay-panel/ab836c0/` in the shared data root.
Two executions from the same exact source archive reproduced the report.
[Execution receipt](validation/ensemble_site_relay_panel_execution.json)
