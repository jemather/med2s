# Diagnostics

`med2s_diag` runs four cheap checks; there is no bootstrap. `tests()` selects
among `anticipation placebo trend clusters`, and the default is all four. Pass
the same `anticipation()`, `covars()` and `x()` as the estimate.

```stata
med2s_diag, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state)
```

## Anticipation

Pre-adoption ATTs of $Y$ and $M$ over the `antk()` (default 2) periods just
before adoption, or just before the anticipation window, each with the did2s
first-stage-corrected cluster SE. It flags when either p < 0.025.

A flag means raise `anticipation()`; no flag is weak evidence. The two ATTs
have complementary power: the $Y$ ATT catches anticipation in $Y$ about 99% of
the time, while the $M$ ATT is the only signal when only $M$ anticipates, with
under 45% power. Its false-alarm rate is close to 5% except with few, unequal
clusters: about 10% at 50 skewed clusters, 6–7% at 50 equal-sized or 210 skewed
clusters.

## Placebo grid

The adjusted b-path over a grid of windows, `gap()` (default 0 1 2 3) by
`k()` (default 3). Robustness only: the adjusted $b$ should be stable across
windows. (Drift in $b$ with the gap is *not* an anticipation test.)

## Unit-trend test

Tests for unit-specific linear trends in the untreated first-stage residuals
of $M$ (the gate) and $Y$, and reports the slope $\beta$ of the units' $Y$
trends on their $M$ trends. Trends in $M$ attenuate the adjusted b-path toward
$\beta$ while the signal flag stays silent: in simulation $b$ fell from 0.80 to
0.33 at strong trends with the flag off, and the test fired in every panel.

With one unit per cluster the test uses an F reference. When clusters contain
several units (treatment assigned to groups) it uses a cluster-robust
$t(G-1)$, because shocks shared within a cluster make the units' trends move
together. Settle `anticipation()` first: unmodelled anticipation looks like a
unit trend and trips the test.

## Joint-growth test

The event-time profiles of the a-path (mean $u^M$ on treated rows at each event
time) and of the residual direct effect (the same for $u^Y$, minus $b$ times the
a-path), over event times where at least `minsupp()` (default 0.5) of the
event-time-0 units are still observed. Each profile's linear slope is tested
two-sided with the did2s first-stage-corrected cluster SE; `growth_flag` is set
when both slopes have p < 0.05.

**Why both.** The within b-path is a slope of $u^Y$ on $u^M$ across treated rows.
If the mediator shift and the direct effect both change with event time, $u^M$
and $u^Y$ drift together inside each treated unit for a reason other than
transmission, and $b$ absorbs the drift. Either one changing alone produced no
such covariance and did not bias the estimator in simulation; both together
biased the NIE by about +7% when the shift grew 10% and the direct effect 15%
per period, and by about +24% at twice those rates. `growth_dir` is the predicted
direction of the bias. The flag detects the condition, not its size in your
data: report it as a limitation.

The direct-effect slope's SE includes the sampling error of $b$ (delta method);
`growth_nde_se_fixed` is the SE without it.

## Clusters

Number of clusters, clusters with treated rows, units, and the effective
number of clusters $1/\mathrm{HHI}$ of row shares.

## How the references were checked

On unclustered designs from 50 to 3,000 units and 10 to 24 periods, the
analytic references' false-alarm rates were 3–7%, and their power matched the
simulation-calibrated thresholds used in developing the method. Under clustered
assignment (20 to 210 clusters, shared cluster-by-year shocks) the
cluster-robust unit-trend test raised 2–4% false alarms, where the unit-level F had raised
13–15%; its power stayed high: 84% at 210 clusters against weak trends and
99–100% against moderate ones. At roughly 34–50 clusters the signal flag, the
anticipation check and the joint-growth test run liberal (about 10%, 10% and 7%); this is
documented rather than corrected.
