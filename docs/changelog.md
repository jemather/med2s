# Changelog

## 1.1.0 (2026-12-28: Stata, Python, R)

Everything since 1.0.0. Development builds before this release already
carried the number 1.1.0; each file's header dates its changes.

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
- **Compact output.** `med2s`, `med2s_ci`, `med2s_diag`, `med2s_sens` and
  `med2s_report` print an estimation-table header and one short table each,
  with one-line notes only when something applies. Explanations moved to the
  help files and this site. Nothing printed before has been lost: every value
  is still returned. `med2s_report` fits 80 columns and stars weighted runs.
- **Undefined replications are no longer reported as errors.** Stata's
  `simulate` printed `x` and "Error occurred" for every replication with a
  missing statistic, including those whose b-path is undefined because the
  resampled $d \le 0$. `med2s_ci` now runs its own replication loop, which
  gives identical draws for a given seed. `x` now marks only a replication
  in which `med2s` failed. The table has a *Valid reps* column, a note counts
  undefined replications, and the draws gain `rc`, `med2s`'s return code.
  New returns: `nundef`, `nfail`. See
  [undefined replications](guide/inference.md#undefined-replications).
- **R: `med2s_ci` percentiles now match Stata's.** R computed the 95% bounds
  at the proportion `(1 - level)/2`, which is 0.025000000000000022 in floating
  point. When B × 2.5% is a whole number (B = 40, 200, 1000) the lower bound
  took a single draw where Stata's `_pctile` averages two. Checked on 88
  bounds against `_pctile` on the same draws: largest difference 4.4e-16
  (15 differed before). `med2s_report` and `med2s_sens` were already exact.
- **Help text:** the signal-flag section said the `med2s_ci` interval is
  "valid either way". The $b$, NIE and NDE percentiles use only the
  replications in which $b$ is defined; the text now says so.
- **One treated cluster.** With a single cluster the clustered SEs are 0, as
  in Stata. Python raised `ZeroDivisionError`, which stopped `med2s_ci` when
  a replication drew one treated cluster; R returned `NA` for `b_pl_se`.
  Tested against Stata in all three.
- **No placebo rows left.** When the placebo refit keeps no rows, the note
  says so instead of "d = v1 − v0 ≤ 0". Python no longer emits a
  `RuntimeWarning` in that case. Values unchanged.
- **Python: string columns are refused.** Outcome, mediator, treatment,
  `absorb`, `unitvar`, `timevar`, `x`, `covars`, `covarsm` and `weights` must
  be numeric, as in Stata. They were coerced with `pd.to_numeric`, so ids
  containing letters became missing and their rows were dropped without a
  message. `cluster` may still be a string.
- **Help text:** the Singletons section said a cohort is lost at
  `adjgap+adjk+1` pre-periods; the gap rows stay in the placebo refit, so it
  is lost at `adjk+1` (fewer under `adjgap(1)`).
- **Coverage claim narrowed.** The help file and the [Validation](validation.md)
  page said the percentile intervals cover at nominal rates down to 25 units.
  The simulations measured that for the NIE, NDE and b-path intervals, not the
  total's. Both now say so, and add the total's measured coverage with few
  treated units: .935 at 25 units (18 treated), .922 at 50 (35 treated).
- **Python: an `x()` variable constant within unit.** The unit effect absorbs
  it, so Stata's `areg` omits it from the within b-path regression. Python
  kept it in the residual degrees of freedom, so `b_dev_se` under
  `adjust='none'` was slightly off: .0248832 against Stata's .0248754 on a
  test panel. It now equals Stata's. Coefficients were unchanged, and so was
  every value under `adjust='placebo'`, which has no analytic SE.
- **Python: rows without a unit id in `med2s_ci`.** The point estimate leaves
  them out. With `cluster` above the unit, the bootstrap resampled them as one
  extra unit. They are now left out there too, as in Stata and R. Data in
  which every row has a unit id give the same draws as before.
- Citation metadata (`CITATION.cff`) gives the author's ORCID.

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

