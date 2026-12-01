# Reporting results

How to write up med2s results: what to say in the methods section, what goes in
the main table and the appendix, and a checklist. The workflow that produces
the inputs, and the design choices to make first, are on
[Workflow](workflow.md).

## Estimation (methods section)

Describe the estimator in four sentences:
- First-stage residualization on untreated observations (Gardner 2021).
- The a-path from the mediator's deviation from its counterfactual.
- The b-path from within-unit variation among treated observations, corrected with pre-adoption placebo periods.
- A cluster bootstrap with 1,000 replications, clustered at the assignment level, that re-estimates everything and is reported as percentile intervals.

State `anticipation(p)` and the placebo window if they differ from the defaults (gap 1, k 3).

## Assumptions (methods section)

State three assumptions:
1. **Parallel trends for the outcome and for each mediator.** Support it with event studies in the appendix, and with the `med2s_diag` unit-trend test, which tests for unit-specific trends in the mediator.
2. **Placebo periods represent the mediator's ordinary variation.** The placebo correction removes confounding that is present before and after adoption. It does not remove confounding created by treatment; the sensitivity analysis assesses that.
3. **Mediator validity.** The measured mediator reflects the mechanism, not a by-product of treatment. Argue this for the application; it is not a parameter. If a second indicator of the mediator from an independent source exists, report it.

## Main results table

One row per mediator, from `med2s_report`. For the bundled example (one mediator, 1,000 replications, seed 20261130):

| Mediator | Total | Indirect (NIE) | Direct (NDE) | t_d | Signal share | Breakdown share |
|---|---|---|---|---|---|---|
| m | 1.401 [1.225, 1.579] | 0.828 [0.622, 1.083] | 0.573 [0.303, 0.805] | 7.2 | 0.56 | 0.80 |

A mediator whose $t_d$ is below 1.645 appears in the same table with
"not identified" in place of its NIE and NDE.

Conventions:
- **Keep mediators that fail.** A mediator whose t_d falls below 1.645 is reported as **not identified**, not dropped, so readers see that it was tested.
- **Put the breakdown share in the main table.** It belongs next to the estimate, not only in an appendix, because it tells readers how fragile each indirect effect is.
- **Report the number of clusters.** Put it in the table notes.
- **Note that the total effect is shared.** It is identical across mediators estimated on the same sample; say so in the notes.

Suggested table notes:

> Cluster bootstrap over [regions, the level at which treatment is assigned; G = …], 1,000 replications; 95% percentile intervals. t_d tests whether treatment adds within-unit mediator variance, which the indirect effect requires. Mediators with t_d below 1.645 are reported as not identified. Signal share is the fraction of treated-period mediator variance attributable to treatment. Breakdown share is the share of the treatment-induced mediator–outcome covariance that treatment-induced confounding would have to explain for the indirect-effect interval to include zero. It is conservative if part of the measured mediator's response does not affect the outcome.

**With fewer than about 100 clusters,** also report `med2s_ci`'s one-sided bootstrap bound for d. At that size the analytic t_d is liberal: it passes an unidentified mediator about 10% of the time at 34 clusters, against a nominal 5%. The bootstrap bound is better but not exact, at about 8%.

## Sensitivity paragraph (results section)

> The placebo correction cannot rule out confounding created by treatment itself. For each mediator we therefore report the breakdown share. The indirect effect through [mediator 1] remains distinguishable from zero unless such confounding explains more than [x]% of the treatment-induced mediator–outcome covariance. The effect through [mediator 2] is fragile, with a breakdown share of [y], and we treat it as suggestive.

Calibrating language for the breakdown share (a suggestion, not a statistical rule):
- **Below about 0.25:** the result is fragile.
- **0.25 to 0.5:** moderate.
- **Above 0.5:** confounding would have to account for most of the co-movement.

## Appendix

**A. Pre-trends.** An event study (e.g. Callaway–Sant'Anna) for the outcome and each mediator.

**B. Identification diagnostics, from `med2s_diag`:**
- **Anticipation check.** The pre-adoption ATTs of Y and M with their p-values. State the `anticipation()` you chose and why.
- **Unit-trend test.** Its statistic and p for the mediator, and the trend slope beta. It uses a cluster-robust reference when treatment is assigned to groups of units. If it fires, say so as a limitation: unit trends in M bias the indirect effect toward zero, and the signal flag does not detect them. Read it only after settling `anticipation()`, because unmodelled anticipation also trips it.
- **Joint-growth test.** If both the a-path and the direct-effect profiles grow with time since adoption, say that the indirect effect may be overstated. In simulation, joint growth biased it upward by about 7%. Either one growing alone did not.
- **Placebo-window grid.** The adjusted b-path across gap × k, as a robustness table.
- **Cluster counts.** G, clusters with treated rows, and the effective number of clusters.
- **Unadjusted NIE.** For comparison, with one sentence on why it is biased: it is diluted by ordinary mediator variation.

**C. Sensitivity grid.**
- The `med2s_sens` table at pi = 0 (share from 0 to 1, NIE and NDE with CIs).
- Optionally, one set of rows at a stated pi, labeled as assuming that part of the mediator's measured response does not transmit. That is less conservative: the breakdown share is unchanged, and |NIE| is larger by 1/(1 − pi).

## Figures

A sensitivity figure is not recommended by default. At pi = 0 the indirect effect is exactly linear in the confounding share, NIE(share) = (1 − share) · NIE, and its interval shrinks nearly linearly. A plot adds nothing that the breakdown share and the appendix grid do not already say. If several mediators are compared, a single dot plot of breakdown shares can replace a table column.

## Checklist

- [ ] `cluster()` at the level at which treatment is assigned; G reported.
- [ ] `anticipation()` chosen from the setting and stated, with the `med2s_diag` anticipation check as support.
- [ ] 1,000 bootstrap replications, seed reported.
- [ ] Default placebo window (`adjgap(1) adjk(3)`), or deviations justified.
- [ ] Mediators flagged by t_d listed as not identified, not dropped. Bootstrap bound for d reported if G is below ~100.
- [ ] `med2s_diag` unit-trend test reported; a firing test stated as a limitation.
- [ ] Breakdown share in the main table, at pi = 0.
- [ ] If `unid_n` > 0 (rows dropped as not identified by the first stage), the count stated and the reason (disconnected fixed effects) given.
- [ ] Mediator-validity argument in the assumptions.
- [ ] Pre-trend event studies, diagnostics and the sensitivity grid in the appendix.
