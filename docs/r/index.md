# R

The R package implements every command of the Stata package. It was written
against a specification of the method rather than ported from the Stata code,
and is tested against Stata 1.0.0's returned values. Repository:
[jemather/med2s-r](https://github.com/jemather/med2s-r).

```r
remotes::install_github("jemather/med2s-r")
```

```r
library(med2s)
d <- read.csv(system.file("extdata", "med2s_example.csv", package = "med2s"))
fit <- med2s(d, yname = "y", mname = "m", treatment = "d",
             idname = "unit", tname = "year", cluster_var = "state")
fit$nie; fit$nde; fit$lowsignal

diag <- med2s_diag(d, "y", "m", "d", "unit", "year", cluster_var = "state")
ci <- med2s_ci(d, yname = "y", mname = "m", treatment = "d", idname = "unit",
               tname = "year", cluster_var = "state", n_bootstraps = 1000,
               seed = 20261130)
med2s_sens(ci)$breakdown_share
med2s_report(list(ci), labels = "m")
med2s_save_draws(ci, "draws_m.csv")   # the shared draws layout (also read by Python)
```

| Stata | R |
|---|---|
| `med2s` | `med2s()` |
| `med2s_ci` | `med2s_ci()` |
| `med2s_diag` | `med2s_diag()` |
| `med2s_sens` | `med2s_sens()` |
| `med2s_report` | `med2s_report()` |
| `med2s_firststage` | `med2s_firststage()` |

R names follow R conventions: `yname`, `mname`, `idname`, `tname`,
`cluster_var`, `covars_m`, `keep_singletons`, `n_bootstraps`, and `level` as
a proportion (0.95). The returned NIE and NDE are `nie` and `nde` (Stata's
`dev_nie`, `dev_nde`); everything else keeps the Stata name. The absorbed
fixed effects are unit and period (`absorb()` with more terms is Stata and
Python only). With fixest installed (the default engine), first stages are
solved by fixest; otherwise by an exact dense reference engine for small panels.

## How it is checked against Stata

`tests/testthat` compares R with Stata med2s 1.0.0 on the same panels as the
Python package: every quantity `med2s` returns on 5 panels × 11 option sets,
every `med2s_diag` scalar and placebo-grid entry on 5 panels × 7 option sets,
and every `med2s_sens`/`med2s_report` entry on Stata's own bootstrap draws.
Tolerances are 1e-8 relative (fixest's solver precision) for the estimates and
1e-10 for the sensitivity grids; all pass. On the bundled example, R matches
Stata to 2e-11.

R's `b_pl_se` is clustered by `cluster_var`, which defaults to the unit, so it
differs from Stata's and Python's when they are called without `cluster()`
(they then report the OLS SE).
