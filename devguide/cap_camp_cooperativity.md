# Compare sequential cAMP binding and dynamics in CAP

For the isolated N-terminal CAP homodimer, the published dissociation
constant for the second cAMP step is 100 times the first. Two identical
independent sites already give a stepwise ratio of four. Accounting for
that multiplicity gives a 25-fold intrinsic weakening under the
equivalent-site model. The calorimetry and NMR report different quantities
that help explain the weakening. [AlloMT #101](https://git.uibcdf.org/MolI/allomt/issues/101)

## Start from the measured system

Popovych and colleagues studied the CAP N-terminal domain (residues
1–138) as a homodimer. They fitted the titration of cAMP using the
sequential site model in Origin 7.0. Figure 7 gives the binding
constants and energy terms below. Figure 9 confirms the concentration
unit is µM. The experiment used 50 mM potassium phosphate, 500 mM KCl
and 1 mM TCEP at pH 6.0. Keep this construct and condition with the
measurements. The [portable fixture](validation/cap_camp/observations.json)
transcribes the published summaries. [Primary study](https://doi.org/10.1038/nsmb1132) ·
[ITC model convention](https://ibmc.cnrs.fr/wp-content/uploads/2020/07/MAU130010-Rev-D-ITC-Data-Analysis-in-Origin-Tutorial-Guide-1.pdf#page=112)

| Binding step | Stepwise Kd (µM) | ΔG (kcal/mol) | ΔH (kcal/mol) | −TΔS (kcal/mol) |
| --- | ---: | ---: | ---: | ---: |
| First cAMP | 0.04 | −10.3 | −1.8 | −8.5 |
| Second cAMP | 4 | −7.5 | −2.9 | −4.6 |
| Second minus first | | +2.8 | −1.1 | +3.9 |

Check the identity ΔG = ΔH + (−TΔS) in each row. The second step has
more favorable enthalpy and less favorable total entropy. The net
penalty is +2.8 kcal/mol. The input contains author-fitted summary
values. This reproduces the arithmetic. Re-estimating uncertainties
would require the calorimetric heats and fit details.

## Account for the number of ways each step can occur

In the sequential convention a singly occupied dimer represents both ways
to fill one site. At free ligand concentration `L`, the Adair binding
polynomial gives unnormalized weights

```text
empty = 1
one bound = L / Kd1
two bound = (L / Kd1) × (L / Kd2)
```

Divide each weight by their sum to obtain a population fraction. An
equivalent independent site with intrinsic dissociation constant `k`
gives the weights `1, 2(L/k), (L/k)²`. Matching terms gives
`Kd1 = k/2` and `Kd2 = 2k`. For the CAP comparison, equivalence of
the two vacant sites gives an intrinsic empty-neighbor Kd of
`2 × 0.04 = 0.08 µM`. With the partner occupied the intrinsic
Kd is `4/2 = 2 µM`. The association factor is `0.08/2 = 0.04`
relative to independence. This conversion assumes equivalent sites in
the vacant dimer. [Adair's original formulation](https://doi.org/10.1016/S0021-9258(18)85018-9)

Use a control with the same free-ligand half-saturation point
`sqrt(Kd1 × Kd2) = 0.4 µM`. Its stepwise Kd values are 0.2 and
0.8 µM. At the midpoint, the fitted CAP model allows much more
singly occupied dimer than the independent control.

| Model at 0.4 µM free cAMP | Empty | One bound | Two bound |
| --- | ---: | ---: | ---: |
| CAP stepwise model | 8.3% | 83.3% | 8.3% |
| Equivalent independent sites | 25.0% | 50.0% | 25.0% |

The midpoint maximizes the fraction with one cAMP for these two
constants. The fitted model describes an enriched intermediate with
minor populations of the other states. The table varies **free** cAMP.
Converting an experimental total mixing ratio into fractions requires
a matched mass balance and binding conditions.
The reported spectral assignment and the fractions from this model
are different observations and calculations.

As a second analytical control, use two **unequal independent** sites.
Their microscopic Kd values of about 0.0404 and 3.9596 µM give the
same binding polynomial as the fit. Their sum is 4 µM and their
product is 0.16 µM². The occupancy curve alone is compatible with both
intrinsic heterogeneity and symmetric negative cooperativity. The
unequal-site control matches the occupancy polynomial. It has no
experimental assignment to the two CAP subunits or fit to the heat
or relaxation measurements.

## Interpret the NMR channels separately

| Observable | First cAMP | Second cAMP |
| --- | --- | --- |
| Backbone chemical shifts | Most changes localize to the occupied subunit and the interface. The vacant binding pocket has little response. | The second subunit takes on the occupied shift pattern. |
| Slow conformational exchange, µs–ms | Exchange broadening increases across both subunits. | The exchange seen in the singly occupied dimer is strongly suppressed. |
| Fast backbone dynamics, ps–ns | Changes are localized, with little response in the vacant core. | Spectral densities and order parameters indicate widespread rigidification. |

The fast backbone order-parameter analysis gives the authors'
estimates of `−TΔS_conf` as +3.2 and +18.1 kcal/mol per step.
The difference is +14.9 kcal/mol, alongside the **total** calorimetric
entropy contrast of +3.9 kcal/mol. The model used for the order
parameters treats motions as independent and the authors describe the
estimate as an upper bound. Both contrasts support a larger penalty
for the second step. Their magnitudes describe different quantities.
[Primary figures and supplement](https://www.nature.com/articles/nsmb1132#supplementary-information)

The CPMG fits in Figure 4 illustrate another distinction. The
fast-exchange data constrain `k_ex` and the product
`p_A p_B (Δω)²`. Using the representative Leu113 fit
`k_ex = 1100 s⁻¹`, an excited-state fraction of 0.05, 0.10 or 0.20
can give the same product if the shift separation relative to the
0.10 case is 1.3765, 1.0000 or 0.7500, respectively. These are
analytical alternatives. The input provides no measured fraction for
these alternatives and the replay makes no new relaxation fit.

We retrieved the publisher's shift, relaxation and order-parameter
supplements as PDFs. The publisher catalogue lists figures and a
discussion. No matched residue-level numerical table was located in
the inspected sources. This case keeps the reported NMR summaries at
their printed precision and records each source figure.
The acquisition URLs and checksums are in the
[execution receipt](validation/cap_camp/manifest.json).

## Reproduce the tutorial

From the repository root, run with Python 3.11–3.14. The numeric replay
uses only the standard library and the checkout. Omit `--with-nmr`
to derive only the binding and occupancy results. The optional Ackredit
run records Adair as the executed binding calculation and Popovych
and colleagues as the experimental source. The NMR extension records
its own use of the paper only when requested.

```bash
export PYTHONPATH=src
output=$(mktemp -d)

python -B -S examples/replay_cap_camp_cooperativity.py \
  --with-nmr --output "$output/cap.json"

# In an environment with Ackredit
python -B examples/replay_cap_camp_cooperativity.py --with-nmr \
  --output "$output/cap-credited.json" --bibtex "$output/cap.bib"
```

The binding replay returns 100 for the stepwise ratio, 4 for the
independent ratio and 25 for the intrinsic ratio under the symmetric
model. The NMR branch preserves the fast and slow observations and
returns the three equal-product controls. An extra scale check using
the reported NMR temperature gives `RT ln(100) = 2.774 kcal/mol`,
consistent with the rounded ITC contrast. The ITC temperature itself
is not established by this scale check. The tutorial assesses the
measured construct and conditions. Generalizing to full-length CAP
or estimating absolute NMR populations would require separate data.
