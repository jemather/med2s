# Python API reference

Arguments mirror the [Stata options](../stata/reference.md#options): column
names for variables, lists for `absorb`, `x`, `covars`, `covarsm`. Invalid
input raises `Med2sError`.

## `med2s()`

```python
med2s(data, outcome, mediator, absorb, treatment, cluster=None, x=None,
      covars=None, covarsm=None, unitvar=None, timevar=None,
      adjust="placebo", version="dev", adjgap=1, adjk=3, anticipation=0,
      sigcrit=1.645, minsignal=0.0, lean=False, keep_singletons=False) -> Med2sResult
```

`Med2sResult`: `.r` (dict of every scalar under the Stata `r()` names),
`.total`, `.nie`, `.nde`, `.a`, `.b`, `.lowsignal`, `.warnings`, `.summary()`.

## `med2s_ci()`

```python
med2s_ci(data, outcome, mediator, absorb, treatment, cluster, reps=1000,
         seed=None, level=95, lean=True, **med2s_options) -> Med2sCI
```

Cluster bootstrap: resample clusters with replacement, give each resampled
copy of a unit its own id (and its own cluster id when clustering above the
unit), re-run every first stage. Percentiles use Stata's `_pctile` definition.

`Med2sCI`: `.point`, `.table` (estimate, bse, lo, hi, nvalid), `.draws`,
`.signal` (`d_bse`, `d_lo`, `d_hi`, `d_lo1s`, `boot_lowsignal`, `se_ratio`),
`.to_draws()` (the Stata draws-file layout), `.save_draws(path)` (CSV in that
layout, read by `med2s_sens`/`med2s_report` and by the R package).

## `med2s_diag()`

```python
med2s_diag(data, outcome, mediator, absorb, treatment, cluster,
           tests=("anticipation", "placebo", "trend", "clusters"), x=None,
           covars=None, covarsm=None, anticipation=0, adjgap=1, adjk=3,
           gap=(0, 1, 2, 3), k=(3,), antk=2, minsupp=0.5, sigcrit=1.645,
           keep_singletons=False) -> Med2sDiag
```

`Med2sDiag`: `.r` (`ant_*`, `trend_*`, `growth_*`, `cl_*` under the Stata names),
`.placebo` (DataFrame: gap k N b_pl b_pl_se signal t_d b_adj nie adopt_idx
npre), `.summary()`.

## `med2s_sens()` and `med2s_report()`

```python
med2s_sens(draws, share=(0, 0.1, ..., 1), pi=(0,), level=None,
           tolerance=0.0005, nobreakdown=False, force=False) -> Med2sSens
med2s_report(draws_list, labels=None, pi=0.0, level=None, export=None,
             force=False) -> pandas.DataFrame
```

`draws` is a `Med2sCI`, a DataFrame in the draws layout, or a CSV in that
layout (written by `save_draws`, by R's `med2s_save_draws`, or exported from a
Stata draws file).
`Med2sSens`: `.table` (share pi b_S nie nie_lo nie_hi nde nde_lo nde_hi
nvalid ci_has0), `.breakdown`, `.breakdown_share`, `.r`.

## `first_stage()`

```python
first_stage(y, fes, treat, keep, covars=None, tol=1e-12, maxiter=2000,
            screen_ident=True, keep_singletons=False) -> (resid, info)
```

The two-stage DiD first-stage residual on every kept row (NaN elsewhere);
`info` counts the rows dropped by the support, singleton and identification
screens.
