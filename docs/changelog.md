# Changelog

## 1.1.0 (in development: Stata, Python, R)

- **Weights.** `med2s` and `med2s_ci` accept `[pweight]` and `[aweight]` in
  Stata (treated alike), and `weights=` in Python and R. Weights must be constant within each unit. Every first stage
  is weighted least squares, and the Total, a-path, b-path moments and signal
  test are weighted. With equal weights, results are identical to 1.0.0. See
  [Weights](guide/weights.md). `med2s_diag` takes the same weights: the
  anticipation ATTs, the placebo grid and the joint-growth test are weighted,
  with did2s's weighted corrected SEs. The unit-trend statistic still counts
  each unit once, and its slope and correlation are weighted. Effective G uses
  weight shares.
- **Fix:** `med2s_ci` failed with r(111) after the reps when the `saving()`
  file name was in quotes (needed for paths with spaces).
- Unweighted results are bit-identical to 1.0.0 in Stata. The Python and R
  reference fixtures regenerate unchanged.
- Python: the README's status section said `med2s_diag`, `med2s_sens` and
  `med2s_report` were not ported; they are.

## 1.0.0 (Stata, Python, R)

First public release of all three implementations, which share the method,
options, defaults and example data and are tested against each other.

**Stata 1.0.0** equals the last internal build (dev 4.3) plus:

- **Identification screen.** Treated and placebo rows whose first-stage
  counterfactual is not identified by the untreated rows (their unit and
  period lie in different connected components, or more generally their row is
  outside the untreated design's row space) are dropped and counted
  (`r(unid_n)`, `r(pl_unid_n)`), instead of being estimated under an arbitrary
  normalization, under which Total and a could move.
- **Singletons are dropped** in every first stage, to a fixed point, as in
  reghdfe, with counts (`r(sing_n)`, `r(sing_lost)`, `r(pl_sing_n)`,
  `r(pl_sing_lost)`) and a note. `keepsingletons` keeps them, the internal
  builds' behaviour; with it the package reproduces the frozen r3.8
  implementation to 1e-9.
- **`r(sig_F)`** is $t_d^2$. Internal builds returned $-t_d^2$ when $t_d < 0$
  (macro expansion of `` `t'^2 ``).
- **The joint-growth test** tags each event time on its first kept row. Internal builds used the
  first row in sort order, so an event time whose first row had been screened
  out was dropped.
- Version numbering restarts at 1.0.0. File headers keep the internal history
  as "dev 4.x".
- Example data as one CSV shared by all three packages; a self-contained test
  (`tests/test_med2s.do`); this documentation site.

**Python 1.0.0**: first release; every Stata command.

**R 1.0.0**: first release. Compared with the September 2026 development
version: `covars` now enter the first stages only, and a new `x` argument
covers the a- and b-path regressions (as in Stata); `med2s_diag`,
`med2s_sens`, `med2s_report`, `med2s_draws` and `med2s_save_draws` are new;
`b_pl_se`, the placebo composition readouts and the screen counts are
returned; bootstrap percentiles use Stata's definition (type 2).

## Internal builds (not released)

- **dev 4.3** (2026-09-23): the direct-effect slope's SE in the joint-growth test includes the
  sampling error of b (delta method).
- **dev 4.2**: the joint-growth profiles become a test: corrected SEs for both event-time slopes,
  the joint-growth flag and the predicted direction.
- **dev 4.1.1** (2026-09-22): string `cluster()` ids fixed in `med2s_diag` and
  `med2s_ci`; string ids relabelled in bootstrap replicates; rows with a
  missing cluster id dropped.
- **dev 4.1**: the unit-trend test becomes cluster-aware.
- **dev 4.0** (2026-09-22): first package build from the do-file
  implementation (r3.8). Defaults set to the validated specification
  (`adjust(placebo)`, within b-path). Removed: `bpath()`, `cohort`,
  `diagnose`, `trim()`; in `med2s_diag`, the gate, ratio, cohort, permwin and
  negctrl tests.

