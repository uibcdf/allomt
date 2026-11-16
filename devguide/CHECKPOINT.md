# Local pause and restart checkpoint

**Status:** paused at Diego's request on 2026-11-15, America/Mexico_City
(2026-11-16 UTC). **Reason:** reported GitHub account suspension.
**Delivery:** local repository only; this checkpoint is intentionally unpublished.
**Restart owner:** Diego Prada Gracia.

This is the entry point for a future session. It preserves the state reached
after scientific discussion R03 without selecting another method, API or
implementation priority. Preparation uses local files and previously recorded
evidence; GitHub availability has not been tested.

## Hold and resumption condition

Project work pauses after this handoff. Do not interact with origin or GitHub,
including read-only API/CLI/browser requests, access probes, fetch/pull/push,
guide synchronization, issue/Discussion updates or CI dispatch/inspection.
Do not retry on a timer. Keep the remote configuration and existing work intact.
The earlier authorization to push directly does not override this newer hold.

Local checkpoint commits are authorized and remain on the local branch. Resume
remote operations only when Diego confirms recovery and resumption. Dates,
cached refs and successful local checks do not establish restored access.
No account repair, remote setting change or new scientific work is part of
checkpoint preparation.

## Source and evidence boundary

| Item | State at checkpoint preparation |
| --- | --- |
| Repository and branch | Local AlloMT clone, `main`; worktree initially clean. |
| Source baseline | `30e6971f9f2ed8b83aa2e6e0d96a82aef17b21d4`, accepting broad objectives and establishing resource curation. |
| Cached `origin/main` | The same `30e6971…` identity at inspection; this is a local tracking ref, not a current remote read. |
| Prior canonical guide receipt | `0d3698b559d8c15b0d3a79abd99e7b5eba01e84e`, preserved in the source history. |
| Checkpoint changes | Local documentation/instruction handoff after that baseline; identify its commit with `git log -1`. An unpublished local lead over the cached ref is expected. |
| Remote state | Unavailable by user instruction; no refresh, publication or remote issue reconciliation is attempted. |

The checkpoint records historical remote observations separately from local
checks. It does not claim a complete offline archive of GitHub or a current
inventory of remote commits, issues, categories or policy releases.

## Scientific agreement to preserve

- [N01–N13](RESEARCHER_NEEDS.md) retain the original researcher vision: sites and
  modulation direction; mechanisms and atomic paths where supportable; reported
  ligands; inexpensive ENM approaches; MD proposals/information-theory analysis;
  ML/AI; permissive third-party integration and stronger native algorithms;
  orthosteric function/structure relationships; ortho-allo bifunctional ligands;
  conformation-selective design; ecosystem/peptide/pharmacophore workflows;
  molecular association including DNA/RNA; and mutation improvement/worsening.
- All ten [P01–P10 extensions](PROPOSED_EXTENSIONS.md) are accepted in R03:
  cryptic opportunities, contextual functional profiles, energetic/kinetic
  coupling, epistasis/rescue/resistance, selectivity/developability, informative
  experiments, calibrated validation, dynamic/conditional mechanisms,
  additional interventions and generative research.
- [OBJECTIVES.md](OBJECTIVES.md) keeps the scope broad and open-ended, with
  multiple conceptual approaches and applications. A later implementation
  increment is not the definition or limit of AlloMT. No universal allostery
  model, fixed pipeline or discussion priority was selected.
- [COMPONENT_RESPONSIBILITIES.md](COMPONENT_RESPONSIBILITIES.md) allocates generic
  cryptic-pocket detection to TopoMT, binding energetics to BindingMT, reusable
  ENM calculations to ElastNetMT, and landscape/state/kinetic work to LandscapeMT.
  AlloMT develops allostery-specific science, algorithms, interpretation and
  composition. Distinguish state-transition paths from atom/residue communication,
  and conformational FELs from binding energies.
- Goal/method-family acceptance does not select a software package, waive the
  initial permissive-license criterion, qualify a provider API or prove a
  scientific prediction. Native allostery-method development remains an explicit
  ambition, alongside provider reuse.

[DESIGN_DISCUSSION.md](DESIGN_DISCUSSION.md) preserves rounds R01–R03 and
agreements G01–G07. This pause is an administrative handoff, not R04.
[DESIGN_QUESTIONS.md](DESIGN_QUESTIONS.md) keeps unresolved details visible;
Q12's goal-acceptance question is resolved, while concrete integrations remain
open. [ARCHITECTURE.md](ARCHITECTURE.md) remains provisional: module layout,
public APIs, result contracts, concrete methods/models, benchmark design and
delivery order have not been settled.

## Actual implementation and engineering status

The source provides an importable `src/allomt` scaffold with empty public exports,
MIT metadata/license, setuptools/versioningit packaging and no required scientific
runtime dependencies. Two existing tests cover import and report lifecycle.
No allosteric predictor, communication algorithm, trained model, MD execution
route or ligand-design operation is implemented. Python metadata targets
3.11–3.14; routine source CI uses 3.14 and the full configured matrix is
schedule/manual. There is no public package/release or scientific qualification.

[ADMISSION.md](ADMISSION.md) preserves the original pre-admission source receipt
and the later independent observation of genuine central admission at
`adaef199b74c6da72ca43c21401c245990c70727`. Central registration is published;
the original `UNREGISTERED` generator/checker results are historical observations,
not current blockers or successful post-admission generation.

The last observed central source was
`8f76336c25f2974ae632fd486b65c9ddd10fd4bd`, naming `policy-v1.6.0` as current.
The local manual policy caller still references `policy-v1.5.12`. Official staged
generation, automatic current-policy enforcement, provider/developer-tool review,
workspace receiving, repository protection and coverage applicability retain their
separate pending scope under #1. Re-resolve the actual current policy after
recovery; these recorded versions are not a claim about the future latest release.

## Owning work and local handoff

The [proposal index](pending_proposals/README.md) remains valid. Its lifecycle
metadata preserves the last recorded issue state; it is not an activity indicator
during the pause. No report was closed, archived or assigned a fabricated new
issue, and no remote issue was updated for this checkpoint.

| Owner/record | Last recorded state | Remaining work after confirmed resumption |
| --- | --- | --- |
| AlloMT #1 — [component foundation](pending_proposals/component_bootstrap.md) | Partial | Receive the actual current official starter/policy; verify the automatic gate and applicable engineering/workspace/protection evidence. Keep registration, source checks and scientific qualification separate. |
| AlloMT #2 — [first scientific increment](pending_proposals/first_scientific_workflow.md) | Open | Choose a bounded implementation contract when commissioned. No case/method/API is selected, and this issue does not gate further objective exploration. |
| AlloMT #3 — [needs and design](pending_proposals/researcher_needs_and_design.md) | Active before the hold | Continue broad researcher-needs rounds and maintain the living documents; preserve all accepted goals and unresolved architecture questions. |
| AlloMT #4 — [resource catalog](pending_proposals/discussions_resource_catalog.md) | Active before the hold | Resume curation and observe UI-only category formats/form rendering; preserve the distinction from source/API evidence. |
| MolSysSuite #201 / #202 | Last recorded coordination routes | Latest-policy rollout / central admission with local receiving still outstanding; inspect actual owner records after recovery. |
| LandscapeMT #1 | Existing owner coordination issue | Agree operation boundaries and eventual contracts with the new provider. Its intended scope is not an implemented API. |

The original #4 UI-receiving review date is **2026-12-15**. The hold does not
turn missing evidence into a pass or silently extend an accepted decision. If
the date passes, revisit its status with the maintainer on resumption; do not
probe GitHub or publish a new deadline automatically.

## Research and catalog available offline

Use [METHODS_AND_TOOLS.md](METHODS_AND_TOOLS.md),
[RESEARCH_LANDSCAPE.md](RESEARCH_LANDSCAPE.md),
[RESEARCH_REFERENCES.md](RESEARCH_REFERENCES.md) and the
[fourteen-tool source/license snapshot](research/tool_inventory_2026_11_15.json).
They preserve the dated scoping review, 29 primary paper/documentation references,
rights distinctions and source-level evidence. This was not a runtime benchmark.
Retain the cutoff and recheck claims when future work depends on freshness.

The [catalog index](discussions/catalog.json) contains actual published identities
for Discussion #5 and eleven entries #6–#16: ProDy, MoCHI, PASSer2.0, AlloViz,
PRS/ESSA, TopoMT pockets, BindingMT binding energies, LandscapeMT coordination,
ASD, task-specific benchmarks and the research dossier. The [upkeep guide](discussions.md)
and General/Ideas source forms are local. Full discussion bodies, later comments
and remote UI state are not archived here and were not retrieved during the hold.
Existing remote links are references, not instructions to access them now.

## Validation and temporary resources

Last previously observed hosted result:
[CI 43802681417](https://github.com/uibcdf/allomt/actions/runs/43802681417) passed
at source `30e6971f9f2ed8b83aa2e6e0d96a82aef17b21d4`. Quality/index and routine
Python 3.14 installation/dependency/pytest steps passed; the schedule/manual-only
full matrix was skipped as configured. Earlier full Linux 3.11–3.14 evidence is
recorded under #1 at the original scaffold's identity; it is not a run of this
checkpoint. No hosted execution or inspection is attempted for the local commit.

Checkpoint preparation uses the existing local Python 3.14.9 and Ruff 0.16.5 for
small offline documentation/governance checks. It does not install dependencies,
repair the shared environment, rerun scientific work or acquire packages/models.
An earlier shared pytest-plugin import problem was avoided for original source
qualification by an isolated environment; do not assume the shared prefix is
qualified or change it merely to prepare this handoff.

The existing agent-owned `/tmp/allomt-init.IriNNV` fixture was observed locally
and retained under #1. It contains original starter/provider snapshots, qualification
and installed-wheel environments, acquisition cache and unreleased development
wheel/source artifacts. Those artifacts predate the current source. Reuse only
after checking their identities and applicability; they do not qualify this head.
Temporary storage may disappear. Restart must rely on committed source, receipts,
environment specifications and recorded evidence, not on that directory's survival.
No sibling worktree, shared environment or retained qualification fixture was changed
or deleted by this checkpoint. No background job or retry was started by this handoff.

Offline closeout checks:

```bash
python devtools/devguide_index.py --check
ruff check .
ruff format --check .
git diff --check
```

**Offline closeout result:** all commands above passed, together with checks of
118 local Markdown links/headings, all developer-guide JSON, eleven catalog
identities and the stable thirteen-need/ten-extension inventories. The canonical
provider guides remain unchanged. Local success is not hosted CI or scientific
qualification; hosted validation of this unpublished handoff is deferred by the
researcher's explicit instruction to avoid origin/GitHub.

## Restart sequence

1. Read root `AGENTS.md`, `devguide/AGENTS.md` and this checkpoint. Confirm with
   the researcher's new instruction that the hold is lifted before any remote
   operation. Until then, leave the project paused.
2. Inspect local status/history and this unpublished checkpoint commit. Preserve
   local/user changes and the configured origin; avoid reset, force-push or
   replacement of the clone. Check local fixture availability without treating
   it as the source of truth.
3. Once access/resumption is confirmed, inspect the remote state before merging
   or publishing. Reconcile any concurrent commits and actual issue/Discussion
   state with the local handoff; verify current policy and provider contracts.
   Preserve existing conversations and evidence. Use the suite status tool for
   coordinated cross-repository work only after remote access is allowed.
4. Remove the active-hold notices only when their condition is met, retaining
   the dated pause history. Validate the actual resulting source; publish local
   checkpoint work through the existing authorized AlloMT route and inspect its
   applicable CI. Keep other UIBCDF changes on their owning issue route.
5. Continue the researcher's chosen work. Broad objective exploration under #3
   can continue independently of choosing #2 or completing every #1 gate.
   Resume #4 curation/UI receiving with its pending evidence explicit. Negotiate
   concrete implementation increments when requested; do not infer a new scope
   limit, method choice or delivery order from this restart sequence.
