# Python

`med2s` for Python implements every command of the Stata package, with the
same options, defaults and returned names. Repository:
[jemather/med2s-py](https://github.com/jemather/med2s-py).

```bash
pip install "git+https://github.com/jemather/med2s-py"
```

```python
import pandas as pd
from med2s import med2s, med2s_ci, med2s_diag, med2s_sens, med2s_report

df = pd.read_csv("med2s_example.csv")
kw = dict(outcome="y", mediator="m", absorb=["unit", "year"], treatment="d",
          cluster="state")
res = med2s(df, **kw)
res.total, res.nie, res.nde, res.lowsignal
res["sig_t"]                      # every Stata r() scalar, under the same name

diag = med2s_diag(df, **kw)       # anticipation, placebo grid, trend tests, clusters
ci = med2s_ci(df, **kw, reps=1000, seed=20261130)
ci.table                          # estimate, bse, lo, hi, nvalid per quantity
med2s_sens(ci).breakdown_share
med2s_report([ci], labels=["m"])
ci.save_draws("draws_m.csv")      # the shared draws layout (also read by R)
```

| Stata | Python |
|---|---|
| `med2s` | `med2s()` |
| `med2s_ci` | `med2s_ci()` |
| `med2s_diag` | `med2s_diag()` |
| `med2s_sens` | `med2s_sens()` |
| `med2s_report` | `med2s_report()` |
| `med2s_firststage` | `first_stage()` |

Bootstrap draws are exchanged between the three packages as CSV in one shared
layout: `ci.save_draws()` here, `med2s_save_draws()` in R, and a Stata draws
file exported with `export delimited`.

## How it is checked against Stata

The test suite (`pytest`, under half a minute) compares Python with Stata med2s
1.0.0, field by field:

- **`med2s`:** every returned scalar on 5 panels × 12 option sets: clustering
  at the unit or above, string cluster ids, `adjust="none"`, `version="both"`,
  `anticipation`, `x`, `covars`, `sigcrit="off"`, `minsignal`, `lean`, a
  disconnected panel, and singleton dropping in every panel's placebo refit.
- **`med2s_diag`:** every returned scalar and the placebo grid on 5 panels ×
  7 option sets, including the corrected SEs of the anticipation check and the joint-growth test.
- **`med2s_sens` and `med2s_report`:** every entry of the grid, breakdown
  shares and table on Stata's own bootstrap draws, including the not-identified
  and error paths.
- **The bootstrap resampler:** Stata's own `bsample` draws for 25 replicates,
  replayed; every replicate's estimates agree.

Largest relative differences: 5e-14 (`med2s`), 1.4e-12 (`med2s_diag`), below
1e-10 (`med2s_sens`/`med2s_report`), 2e-13 (bootstrap replay). The Stata
reference values and the do-files that regenerate them are in the repository's
`tests/` folder.

Random draws come from numpy's generator, not Stata's, so a Python bootstrap
with the same seed is a different, equally valid set of replicates.
