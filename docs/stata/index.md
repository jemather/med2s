# Stata

The reference implementation. Version **1.0.0**, Stata 16 or later; did2s is
not required.

```stata
net install med2s, from("https://raw.githubusercontent.com/jemather/med2s/main/") replace
help med2s
```

| command | role |
|---|---|
| `med2s` | point estimates |
| `med2s_ci` | cluster bootstrap, percentile CIs, saved draws |
| `med2s_diag` | anticipation check, placebo grid, unit-trend and joint-growth tests, cluster counts |
| `med2s_sens` | sensitivity to treatment-induced confounding (from saved draws) |
| `med2s_report` | results table across mediators (from saved draws) |
| `med2s_firststage` | first-stage residual (utility) |

The help file (`help med2s`) is the complete statement of the method, options
and stored results; the [command reference](reference.md) summarizes it.

## Tests

`tests/test_med2s.do` needs only the repository (did2s optional) and runs in a
few seconds:

```bash
cd med2s
stata-mp -b do tests/test_med2s.do
```

It checks recovery of known effects over 30 seeded panels, hand computations
of every moment, the singleton and identification screens, the error paths and
the workflow commands (42 checks; 41 without did2s installed); see
[Validation](../validation.md).
