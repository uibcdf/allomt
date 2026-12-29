# Decision boundaries in contact, binding and assembly analyses

[Audit](CAPABILITY_AUDIT.md#corrections-to-make-first) ·
[Case catalogue](COOKBOOK.md#regression-tests-and-execution-records)

These controls ask whether the same scientific input produces the same
decision across numerical scales and whether ambiguous inputs can acquire
scientific meaning by accident. Run them from the repository root with
NetworkX installed. The additional NumPy check exercises array scalars.
The villin replay has its own [pinned input](violin_communities.md).

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider \
    tests/test_motion_network.py tests/test_thermodynamic_coupling.py \
    tests/test_assembly_distributions.py tests/test_assembly_measurement_planning.py \
    tests/test_communication.py tests/test_violin.py tests/test_ensemble_routes.py
```

## Contact frequency

[Issue #77](https://git.uibcdf.org/MolI/allomt/issues/77) ·
[Tests](../tests/test_motion_network.py) · [Motion networks](pdz2_motion.md)

Consider runs with 1/10 and 7/10 contacts, then replace the second
run with 14/20. Both equal-run means should pass a threshold of 0.4.
Pooling the frames would change the second answer to 0.5. A further
control with 4/10 contacts in each run gives the same mean as the first.
Each case now includes the edge at 0.4 and excludes it at the next
larger floating-point threshold. A run with no contact still counts in
the denominator. The result describes sampling under the chosen contact
definition. It cannot establish that a complete path ever occurred.

### Checking the discarded pairs in PDZ2

The original tables omit pairs that failed the inclusion rule. To test
those pairs too, reuse [the verified trajectory reader](../examples/_pdz2_trajectory.py)
and [the holdout preparation](../examples/measure_pdz2_holdout.py).
Use all ten runs and both sides of the three [balanced splits](pdz2_contrast.md)
for every system and cutoff. The old calculation rounded each run
before summation. With exactly 1,800 frames per run, the independent
integer threshold is 1,350 times the number of runs. This shortcut
specifically requires equal lengths.

Use the [pinned archive and structures](pdz2_sampling.md#full-trajectory-replay)
under the [shared data root](shared_development_data.md) and a temporary
disk-backed working directory. This optional CPU check reads the trajectories
once. It does not launch simulations.

```bash
export ALLOMT_PDZ2_MD=/fast_data_2/MolI/allomt/local_data/trajectories/pdz2-dryad-3r2280gf2
export ALLOMT_PDZ2_STRUCTURES=/fast_data_2/MolI/allomt/local_data/structures
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PYTHONPATH=src:examples python -B - <<'PY'
from itertools import product
from math import fsum, ulp
from pathlib import Path
import os

import allomt
from _pdz2_contrast import HALVES, PAIRS, SPLITS, selected
from _pdz2_holdout import CUTOFFS, MIN_OCCUPANCY, SYSTEM_LABELS
from _pdz2_trajectory import RUNS
from measure_pdz2_holdout import REFERENCE, collect

root = Path(os.environ["ALLOMT_PDZ2_MD"])
structures = Path(os.environ["ALLOMT_PDZ2_STRUCTURES"])
samples, _, _ = collect(root, structures)
lookup = {(c, s, r.label): r for (c, s, _), runs in samples.items() for r in runs}
groups = [tuple(RUNS)] + [selected(s, h) for s, h in product(SPLITS, HALVES)]
assert len(set(groups)) == 7 and len(lookup) == 80
checked = changed = exact = decisions = 0
largest = 0
for c, s, group in product(CUTOFFS, SYSTEM_LABELS, groups):
    runs = [lookup[c, s, f"{s} {i}"] for i in group]
    assert all(r.frames == 1800 for r in runs)
    result = allomt.build_motion_network(
        runs, reference=REFERENCE, min_contact_fraction=MIN_OCCUPANCY,
        provenance=f"PDZ2 threshold regression {c}, {s}, {group}",
    )
    edges = set(result.model.contacts)
    for pair in PAIRS:
        counts = [r.contact_counts.get(pair, 0) for r in runs]
        old = fsum(n / 1800 for n in counts) / len(group)
        current = result.contact_fractions.get(pair, 0.0)
        total = sum(counts)
        assert current == total / (len(group) * 1800)
        assert (pair in edges) == (total >= 1350 * len(group))
        checked += 1
        changed += current != old
        exact += current == MIN_OCCUPANCY
        decisions += (old >= MIN_OCCUPANCY) != (pair in edges)
        largest = max(largest, abs(current - old) / ulp(current))
print(checked, changed, exact, decisions, largest)
PY
```

On 29 December 2026 all 255,360 checks agreed with the integer rule.
There were 4,560 unordered pairs, two distance cutoffs, four systems and
seven run groups. Of those values, 9,309 changed by at most two units
in the last place. None landed exactly at 0.75 and no inclusion decision
changed. The synthetic equality control remains essential. The single-CPU
replay took 220.95 s and peaked at 760,988 KiB on Linux with Python 3.14.10.
The older CSVs retain their original rounding and provenance.

## Reciprocal binding

[Issue #78](https://git.uibcdf.org/MolI/allomt/issues/78) ·
[Tests](../tests/test_thermodynamic_coupling.py) · [Binding cycles](thermodynamic_coupling.md)

At 300 K set the two vacant dissociation constants to 1 µM and 10 nM,
each occupied constant to one quarter of its own reference, and each
bound to the point estimate. The exact ratio of ratios is one. The
residual now equals zero in either ligand order at zero tolerance.
The same check covers products that would overflow or underflow a float.

Moving one occupied constant up or down by one representable step gives
a signed residual. Point bounds then fail zero tolerance and pass a
declared tolerance of 10⁻¹² kJ/mol. An interval from equality to the
higher value leaves zero-tolerance closure unresolved. A second control
uses cross products (n+1)(n−1) and n² at n = 2⁵². Their difference of
one survives even when the caller has reduced the Decimal precision.
This tests numerical resolution. It cannot establish experimental precision.

The [M4 and Aurora A scripts](thermodynamic_coupling.md) were each run
on the pre-fix source `5890a67` and the corrected calculation. The largest
absolute difference across the two reports was 7.11 × 10⁻¹⁵ kJ/mol.
M4 still lacks the reciprocal paths. Aurora A retains a residual of
+1.10 kJ/mol with bounds [−1.66, +4.61] and unresolved closure.

## Assembly history

[Issue #79](https://git.uibcdf.org/MolI/allomt/issues/79) ·
[Comparison tests](../tests/test_assembly_distributions.py) ·
[Downstream tests](../tests/test_assembly_measurement_planning.py)

A response to B after A requires a sample exposed to A followed by B.
The reverse order fails that comparison. An ordered iterator preserves
repeated exposures. Sets and mappings are rejected before constructing
a distribution, functional contrast, design objective, candidate or
measurement exposure. Explicit order records what the experiment did.
It does not establish that two addition orders have different effects.

## Path order and correlation type

- [#80](https://git.uibcdf.org/MolI/allomt/issues/80) uses a single
  [frame](../tests/test_ensemble_routes.py) containing exactly the edges
  0–2, 2–1 and 1–3. The ordered iterator 0 → 2 → 1 → 3 has full support
  both alone and in its family. The same atoms as a set cannot define
  the required edges. The rejection leaves a one-pass frame stream intact.
- [#81](https://git.uibcdf.org/MolI/allomt/issues/81) compares numerical
  correlations of −1 and +1 with Boolean and text inputs. True numerical
  unit magnitudes give zero cost on the [route](../tests/test_communication.py).
  Both directions require numerical observations. The
  [violin reader](../tests/test_violin.py) accepts numerical array scalars
  and rejects a Boolean array mask. Paired numerical NaNs still denote an
  undefined observation. Perfect correlation does not determine causation.

The [four-node check](communication_routes.md) retained the expected change
in the leading route and family supports of zero and one. After verifying
the six input digests, the [Abl replay](ensemble_site_relay_panel.md#replay)
matched the [original report](validation/ensemble_site_relay_panel_execution.json)
byte for byte. These are checks on graph construction and eligibility.
An independent perturbation is still needed to establish a functional role.
