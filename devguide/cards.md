# CARDS correlations between dihedrals

Two angles may visit their rotamers independently yet switch between
quiet periods and rapid transitions at the same time. The native
`analyze_cards` operation follows the dihedral-pair method of
[Singh and Bowman (2017)](https://doi.org/10.1021/acs.jctc.6b01181).
It estimates associations in one condition. Compare the [sampling limits](reporter_sampling.md)
before interpreting a change between conditions.

## Try the method

This example gives both angles a long dwell followed by a burst. The
sampling interval is in ps. All angles, centers and widths in a
`CardsDihedral` share the explicit unit `degree`.

```python
from allomt import CardsDihedral, CardsTrajectory, ThermodynamicQuantity, analyze_cards

angles = (0,) + (180,) * 64 + (0, 180) * 32 + (0,)
traces = tuple(
    CardsDihedral(name, angles, (0, 180), 90, "degree") for name in ("A", "B")
)
segment = CardsTrajectory(
    "two-angle model",
    "synchronous",
    "segment-1",
    tuple(range(len(angles))),
    ThermodynamicQuantity(1, "ps"),
    traces,
    "constructed dwell and burst",
)
result = analyze_cards([segment])
pair = result.pairs[0]
assert pair.dd.frames == 128
assert pair.dd.both_vary and pair.dd.normalized == 1
assert result.dynamics[0].complete_intervals == 65
```

A segment is an uninterrupted time series. Preserve its source frame
indices, optional ordered atom quartets, uniform retained-frame interval
and preparation. Split at gaps, changes of cadence and restarts. Analyze
different cadences, targets and conditions separately. Within a calculation,
names map the same dihedrals across segments. AlloMT checks definitions
and quartets. The caller must verify physical identity and continuity.
The input is unweighted. More frames give a segment more influence.

## From angles to dynamical regimes

The [author's account, sections 2.3.2–2.3.4 and 2.4.1](https://sukritsingh.github.io/thesis/mainch2.html)
describes the core assignment, exponential likelihood ratio, threefold
separation rule and four correlations. AlloMT uses the following explicit
frame conventions.

1. Label cores by center order. A core includes angles within half its
   width of the center on a circle. The boundaries are inclusive and
   neighboring cores need a buffer. Retain the last visited core in
   the buffer. An initial buffer stays unknown until a first core visit.
   A change occurs upon entry into another core.
2. For every assigned frame with a later observed change, count steps to
   the **strictly next** change. Their mean is persistence P. A span
   of d steps contributes waits d through 1. Exchange E is the mean gap
   between **consecutive changes**. The first observed span contributes
   persistence only. Pool observed waits and complete gaps separately for
   each dihedral across continuous segments. Never connect the end of
   one segment to the beginning of another.
3. For each complete interval of length t, call it disordered only if
   `P ≥ 3 E` and `log(P/E) + t (1/P − 1/E) > log(likelihood_cutoff)`.
   The cutoff defaults to 3. Changing it leaves the separation rule fixed.
   A complete interval failing either test is labeled ordered.
4. Label from the first bounding transition up to, and excluding, the
   second. Outside complete intervals keep dynamic labels unavailable.
   This conservative endpoint convention avoids assigning a regime to
   a censored dwell. The first and last dwells may dominate short traces.
   No two changes in the same segment means no exchange estimate unless
   another segment supplies a complete interval.

`CardsAssignment` preserves the original indices of transitions, aligned
rotamer labels and dynamic labels (0 ordered, 1 disordered, `None` unknown).
Persistence and exchange are in sampling steps. Multiply by the retained
frame interval for physical times.

## Read the pair terms

Each unordered pair appears once in the first segment's dihedral order.
The four channels use the same frames with both dynamical labels available.

| Channel | First dihedral | Second dihedral |
| --- | --- | --- |
| `ss` | Rotamer | Rotamer |
| `sd` | Rotamer | Dynamical regime |
| `ds` | Dynamical regime | Rotamer |
| `dd` | Dynamical regime | Dynamical regime |

Each channel reports the empirical mutual information in bits and its
normalized value. Divide by `log₂(min(K₁, K₂))` using declared numbers
of rotamers and two possible dynamical states. Sparse observations leave
the denominator unchanged. Inspect `frames`, `observed_states` and
`both_vary`. A constant label forces zero information. No overlapping
complete frames leaves all four channels and both sums unavailable.
`structural_all` is a separate structural estimate on all jointly
assigned rotamer frames, including censored dwells.

`disorder_mediated` adds normalized SD, DS and DD. `holistic` adds
normalized SS to that sum. These scores can exceed one and can contain
redundant information. Reversing a pair exchanges SD and DS. An
association has no implied causal direction. The calculation does not
estimate a thermodynamic entropy, test significance or implement
residue-neighborhood aggregation and bootstrap dominance calls.
Use [CARDS sampling](cards_sampling.md) for a whole-trajectory permutation
test and bootstrap uncertainty on one prespecified pair and term.

## Five analytical controls

Run the [example](../examples/compare_cards.py) from the checkout.
The first command uses only the standard library. The second needs
Ackredit to export the [method bibliography](scientific_credit.md).

```bash
PYTHONPATH=src python -B -S examples/compare_cards.py
PYTHONPATH=src python -B examples/compare_cards.py --bibtex
```

| Control | SS | SD | DS | DD |
| --- | ---: | ---: | ---: | ---: |
| Offset bursts | 0 | 0 | 0 | 0 |
| Synchronous bursts | 0 | 0 | 0 | 1 |
| Structural only | 1 | 0 | 0 | 0 |
| Structure with disorder | 0 | 1 | 0 | 0 |
| Disorder with structure | 0 | 0 | 1 | 0 |

The first two controls balance all four initial phase combinations.
Each angle undergoes 66 changes per segment and spends 64 classified
frames in each regime. Moving the long dwell of B into the middle of
the burst changes DD while preserving these counts and the structural
independence. The constructed segments isolate the channels. They
are not independent experimental replicates.

## Saved pentalanine replay

The [pinned MolSysMT input](https://git.uibcdf.org/MolI/molsysmt/src/commit/942c8483cfcd63ad5dc864c6caf76323359f27c1/molsysmt/data/h5/traj_pentalanine.h5)
has SHA-256 `aedcb9817e0a398b7a718104e13dd2d94e7819f0536ccea343cf6faa3dc69475`.
The example verifies the file and uses MolSysMT for quartets, angles and
times. PyUnitWizard converts explicitly to degrees and ps. The first
frame is at 10 ps, with 5,000 frames spaced by 10 ps. The technical
control uses two centers per backbone angle, −90° and 90° for φ and
−10° and 170° for ψ. These are local test definitions. The ordinal in
`phi-1` through `psi-5` indexes the five alanines in chain order.

```bash
export ALLOMT_PENTALANINE_H5=../molsysmt/molsysmt/data/h5/traj_pentalanine.h5
PYTHONPATH=src python -B examples/compare_cards.py --pentalanine "$ALLOMT_PENTALANINE_H5"
python -B -m pytest --receptor=llm tests/test_cards.py
```

| Core width | Pairs with shared complete intervals | Common frames per supported pair | Pairs with both SS inputs varying | Pairs with both DD inputs varying |
| --- | ---: | ---: | ---: | ---: |
| 90° | 45/45 | 1,336–4,965 | 45 | 0 |
| 60° | 43/45 | 11–4,950 | 34 | 0 |

With 90° cores every classified frame was ordered. With 60° cores
φ5 had only two transitions enclosing 11 frames, all labeled disordered.
The φ3–φ4 and φ3–φ5 pairs lacked a shared complete interval. No SD
or DS pair had two varying inputs at either width. This replay cannot
resolve disorder coupling. It provides no matched perturbation or
evidence of equilibrium.

On 27 December 2026 the [integration test](../tests/test_cards.py)
matched 50,000 angles to MDTraj 1.11.2 within 0.000016° and checked
both degree/fs and radian/ps policies. The source check used MolSysMT
`942c848`, PyUnitWizard `0.29.5+5.g4b68ca4` and Python 3.14.10.
The test requires the explicit path above and skips when it is absent.
