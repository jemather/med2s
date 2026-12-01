# <img src="https://raw.githubusercontent.com/jemather/med2s/main/docs/med2s.svg" alt="" width="36" height="36"> med2s

[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/jemather/med2s/blob/main/LICENSE)
![Stata 16+](https://img.shields.io/badge/Stata-16%2B-1b4332.svg)
[![Docs](https://img.shields.io/badge/docs-jemather.github.io%2Fmed2s-1b4332.svg)](https://jemather.github.io/med2s/)

**Mediation (natural direct and indirect effects) in staggered-adoption
difference-in-differences, for Stata.**

med2s splits the effect of a staggered, absorbing binary treatment on an
outcome into an indirect effect through a mediator (NIE) and a direct effect
(NDE). It is built on the two-stage DiD first stage of Gardner (2021): the
outcome and the mediator are each compared with their own untreated
counterfactual, and the mediator-outcome slope is estimated within units among
treated observations, corrected with placebo periods before adoption. A signal
test labels mediators whose slope is not identified, and inference is a cluster
bootstrap that re-runs every first stage.

**Documentation: [jemather.github.io/med2s](https://jemather.github.io/med2s/)**
· Python: [jemather/med2s-py](https://github.com/jemather/med2s-py)
· R: [jemather/med2s-r](https://github.com/jemather/med2s-r)

## Install

```stata
net install med2s, from("https://raw.githubusercontent.com/jemather/med2s/main/") replace
net get med2s, from("https://raw.githubusercontent.com/jemather/med2s/main/")
```

The second line copies the example data and do-files to the current directory.
Stata 16 or later; did2s is not required.

## Example

`med2s_example.csv` is a simulated panel of 200 units in 40 states, 2010–2021,
with treatment assigned by state (the same file ships with the Python and R
packages). The true effects are a = 1, b = 0.8,
NIE = 0.8, NDE = 0.5, Total = 1.3.

```stata
import delimited using med2s_example.csv, clear asdouble
med2s_diag, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state)
med2s_ci, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state) ///
    reps(1000) seed(20261130) saving(draws_m, replace)
med2s_sens using draws_m
med2s_report draws_m, labels("m") export(table.csv, replace)
```

| | estimate | 95% CI (1,000 reps) | truth |
|---|---|---|---|
| Total | 1.401 | [1.225, 1.579] | 1.3 |
| NIE | 0.828 | [0.622, 1.083] | 0.8 |
| NDE | 0.573 | [0.303, 0.805] | 0.5 |

## Recommended workflow

1. **`med2s_diag`**: anticipation check, placebo-window grid, unit trends (D1),
   joint growth (D4), cluster counts.
2. **`med2s_ci, saving()`**: cluster bootstrap **at the level where treatment
   is assigned**, 1,000 replications, percentile intervals; report the number
   of clusters.
3. **`med2s_report`** for the results table and **`med2s_sens`** for the
   sensitivity to confounding created by treatment.

Set `anticipation()` generously if adoption could have been foreseen. See
[Workflow](https://jemather.github.io/med2s/guide/workflow/) and
[Reporting results](https://jemather.github.io/med2s/guide/reporting/), and
`help med2s` for the full statement.

## Tests

```bash
stata-mp -b do tests/test_med2s.do
```

Self-contained (did2s optional): recovery of known effects, hand computations
of every moment, the identification screen, error paths and the workflow
commands.

## Status and citation

The methods paper is in preparation. Until it appears, please cite the
software; see [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository"
button gives BibTeX and APA).

## Acknowledgements

The first-stage solver and identification screen are adapted from
[did2s](https://github.com/kylebutts/did2s_stata) by Kyle Butts (MIT License;
see [NOTICE](NOTICE)). The computing for this project was performed at the
[OU Supercomputing Center for Education & Research (OSCER)](https://www.ou.edu/oscer)
at the University of Oklahoma.

med2s is released under the [MIT License](LICENSE).
