# Limitations: failure modes and what catches them

| failure | detected by / remedy |
|---|---|
| mediator shifts only in level | signal flag; report "not identified" |
| anticipation | `med2s_diag` anticipation check (weak for M only); `anticipation()`, set generously |
| unit-specific trends in M | `med2s_diag` unit-trend test; report as a limitation |
| direct effect and shift both growing | `med2s_diag` joint-growth test; report as a limitation |
| treatment-induced M–Y confounding | undetectable; `med2s_sens` |
| clustering below assignment | by design; `cluster()` at the assignment level |
| few or unequal clusters | report G; bootstrap signal bound below ~100 clusters; anticipation check liberal |
| disconnected fixed effects | unidentified rows dropped and counted (`unid_n`) |
| singleton fixed effects | dropped and counted (`sing_n`, `pl_sing_n`); watch the placebo refit, where an early cohort can lose all its placebo rows; `keepsingletons` |

Other boundaries:

- **Treatment must be binary and absorbing** for the placebo adjustment and
  `anticipation()`. Where it switches off, only `adjust(none)` runs, and its
  b-path is biased.
- **Small-cluster liberalness is documented, not corrected.** At roughly 34–50
  clusters the signal flag, the anticipation check and the joint-growth test run at about 10%,
  10% and 7% against a nominal 5%.
- **R absorbs unit and period only.** Stata and Python accept further
  `absorb()` terms.
- **The simulations ran with singletons kept** (the internal builds'
  behaviour). The 1.0.0 default drops them; `keepsingletons` reproduces the
  simulated estimator exactly.
