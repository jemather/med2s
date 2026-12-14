# Weights

!!! note "1.1.0, not yet released"
    Weights are in the development version (1.1.0) of all three packages,
    for `med2s`, `med2s_ci` and `med2s_diag`.

=== "Stata"

    ```stata
    med2s [pweight = pop], outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state)
    med2s_ci [pweight = pop], outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state) saving(draws)
    ```

=== "Python"

    ```python
    res = med2s(df, outcome="y", mediator="m", absorb=["unit", "year"],
                treatment="d", cluster="state", weights="pop")
    ci = med2s_ci(df, outcome="y", mediator="m", absorb=["unit", "year"],
                  treatment="d", cluster="state", weights="pop")
    ```

=== "R"

    ```r
    fit <- med2s(d, yname = "y", mname = "m", treatment = "d", idname = "unit",
                 tname = "year", cluster_var = "state", weights = "pop")
    ci <- med2s_ci(d, yname = "y", mname = "m", treatment = "d", idname = "unit",
                   tname = "year", cluster_var = "state", weights = "pop")
    ```

In Stata, `pweight`s and `aweight`s are accepted and treated alike; in Python
and R, `weights` names the column. A common case is
population weights on state-level data.

## What changes

The weights change what is estimated. Total, $a$, NIE and NDE become weighted
averages over the treated rows: with population weights they describe the
average person rather than the average state.

## The rule: one weight per unit

Weights must be nonnegative and **constant within each unit** (`unitvar()`, by
default the first `absorb()` term), or `med2s` stops with an error. A weight
that moved after adoption, such as a population that responds to the policy,
would itself be an outcome of treatment. Use a fixed value for each unit, such
as its population in a pre-period or base year. Units with weight 0 are left
out. Frequency weights are not accepted.

## Where the weights enter

- **First stage.** Every first stage, including the placebo refit, is weighted
  least squares on the untreated rows.
- **Total and the a-path.** Total and $a$ are weighted means, as are the
  placebo readouts.
- **b-path.** The within-unit moments use weighted unit means and weighted
  sums. They are divided by $\sum_i w_i - \sum_\text{units} w_u$, which is
  $n$ minus the number of units when the weights are equal. As a result, with
  integer weights every point estimate and moment equals the unweighted
  estimate on the panel in which each unit is copied $w$ times. The test suite
  checks this to machine precision.
- **Signal test.** The SE of $d = v_1 - v_0$ sums each row's weighted
  influence within clusters.
- **Bootstrap.** `med2s_ci` resamples clusters, and each row keeps its weight.
  The draws file records the weight, and `med2s_sens` and `med2s_report` show
  it.
- **Diagnostics.** `med2s_diag` takes the same weights.
  - The anticipation ATTs are weighted mean residuals, with did2s's weighted
    first-stage-corrected SE.
  - The placebo grid re-runs `med2s` with the weights.
  - The joint-growth profiles are weighted means per event time, and their
    SEs carry the weights, including the delta-method term for b. The slope
    over event times still counts each event time once.
  - The unit-trend statistic still counts each unit once: it asks whether
    units have their own trends, and its size was checked that way. Its trend
    slope and correlation are weighted.
  - The effective number of clusters uses each cluster's share of the total
    weight.

With all weights equal, the results are identical to the unweighted ones.

## What has and hasn't been measured

The simulation results elsewhere in this guide come from unweighted panels.
That includes the small-cluster rates of the signal flag and of the
diagnostics. The weighted estimator has passed exact checks:
- equal weights reproduce the unweighted results;
- rescaling the weights changes nothing;
- integer weights match duplicated units. If each copy stays in its unit's
  cluster, the cluster sums don't change either, so every SE must match too:
  se(d), the placebo-slope SE, and the anticipation and joint-growth SEs. They
  agree to about 1e-15;
- hand computations of every step agree.

It has also passed a 30-panel recovery check, in which unit effects that differ
with the weight are recovered at their weighted average (`tests/test_med2s_weights.do`).
Python and R reproduce every weighted Stata value on five reference panels and
twelve option sets, and on a replay of Stata's weighted bootstrap resamples:
Python to 3e-13, R to 4e-11. They also reproduce weighted `med2s_diag` on five
panels and seven option sets: Python to 6e-14, R to 8e-10.
