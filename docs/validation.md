# Validation

Two kinds of evidence: tests that the code computes what the method says, and
simulations of how the method behaves.

## Tests of the code

| suite | what it checks | result (1.0.0) |
|---|---|---|
| `tests/test_med2s.do` (Stata) | recovery of known a, b, NIE, NDE and Total averaged over 30 seeded panels; first stage = explicit-dummy OLS; Total, a, all four placebo moments, b and the clustered se(d) rebuilt by hand; $t_d^2$; the joint-growth test's variance identity; Total = did2s ATT; the identification and singleton screens; error paths; the workflow commands | 42 checks pass (the did2s check is skipped when did2s is not installed) |
| development regression suite (Stata) | package (with `keepsingletons`) = the frozen do-file implementation r3.8 to 1e-9, with bootstrap draws bit-identical; cluster-aware unit-trend test rebuilt by hand; joint-growth SEs = did2s event study + `lincom` | 34 + 14 + 24 checks pass |
| Python `pytest` | every value `med2s`, `med2s_diag`, `med2s_sens` and `med2s_report` return = Stata 1.0.0 (5 panels × 12, × 7 option sets; Stata's own draws files); bootstrap replicates of Stata's own draws; recovery; identification; errors | 122 tests pass |
| R `testthat` | every value `med2s`, `med2s_diag`, `med2s_sens` and `med2s_report` return = Stata 1.0.0 on the same panels and draws; the R package's own unit tests (sample construction, both first-stage engines, the signal test, the bootstrap) | 8,966 expectations pass |

On the bundled example, Python matches Stata to 3e-15 and R to 2e-11.

## Simulations

The method was developed and validated in a simulation program of over 430,000
panels (modules M1–M8), run on the OU Supercomputing Center for Education &
Research (OSCER) cluster. The simulated estimator kept singleton fixed effects
(the internal builds' behaviour, `keepsingletons` in 1.0.0). Its headline
results, as stated in the help file:

- The adjusted estimator is root-N consistent over 25 to 40,000 units, and its
  percentile intervals for the NIE, NDE and b-path cover at nominal rates down
  to 25 units when the design assumptions hold.
- The total's interval runs slightly short with few treated units: .935 with 25
  units (18 treated) and .922 with 50 units (35 treated), 1,000 panels each,
  because the bootstrap SE runs 6–8% low there. (A 2026-12 check with the
  Python implementation; M1 did not measure the total's coverage.)
- Clustering at the assignment level: nominal coverage from 20 equal-sized
  clusters; 1–2 points light below about 200 skewed clusters, mostly in the
  NDE. Clustering below the assignment level: NIE coverage .29 to .93.
- Unadjusted within b-path: 22–25% median bias.
- Anticipation: one period too few biases the NIE by about 12% (NDE coverage
  .54 when $Y$ also anticipates); one too many costs about 1% bias and 4%
  precision. The anticipation check: about 99% power for anticipation in $Y$,
  under 45% when only $M$ anticipates.
- Signal flag: liberal below about 700 clusters (false pass about 6% at 136
  clusters, about 10% at 34); the bootstrap bound about 8% at 34.
- Diagnostics: false-alarm rates 3–7% on unclustered designs (50–3,000 units,
  10–24 periods); cluster-robust unit-trend test 2–4% under clustered assignment (20–210
  clusters), with 84% power at 210 clusters against weak trends and 99–100%
  against moderate ones.
- Unit trends in $M$: $b$ fell from 0.80 to 0.33 at strong trends with the
  signal flag off; the unit-trend test fired in every panel.
- Joint growth: NIE bias about +7% when the shift grew 10% and the direct
  effect 15% per period, about +24% at twice those rates.
- Treatment-induced confounding: NIE coverage fell to .22; it is undetectable,
  which is why [sensitivity analysis](guide/sensitivity.md) is part of the
  workflow.

The full record will accompany the methods paper.
