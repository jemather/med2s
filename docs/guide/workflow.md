# Workflow and design choices

For each mediator, run the diagnostics once, then the bootstrap with the draws
saved. Pass both commands the same `cluster()`, `anticipation()` and
covariates.

```stata
med2s_diag, outcome(Y) mediator(M1) absorb(unit year) treatment(D) cluster(region)
med2s_ci,   outcome(Y) mediator(M1) absorb(unit year) treatment(D) cluster(region) ///
    reps(1000) seed(12345) saving(draws_M1, replace)
```

Then build the table and the sensitivity grid from the saved draws; nothing is
refit:

```stata
med2s_report draws_M1 draws_M2, labels("Mediator 1" "Mediator 2") export(table.csv, replace)
med2s_sens using draws_M1
```

## Decide before estimating

### Cluster where treatment is assigned

If treatment varies by region and the units are counties, use
`cluster(region)`. In the simulations, resampling below the assignment level
never reached nominal coverage: NIE coverage was .29 to .93, and worse the more
units each assignment cluster contained. The point estimate does not depend on
`cluster()`; the intervals do. Report the number of clusters $G$.

### Anticipation

If units respond before adoption (announcement effects, pre-emptive behaviour),
those periods sit in the untreated sample, the first stage absorbs part of the
early shift into the counterfactual, and the a-path is biased toward zero by
about 10% per anticipated period. No placebo window can repair this, because
the main first stage is where it happens.

`anticipation(p)` removes the $p$ untreated periods before each unit's adoption
from every stage, as in Callaway and Sant'Anna (2021), and moves the placebo
window back by $p$.

!!! warning "The default is 0. If adoption could have been foreseen, set p generously."
    The costs are lopsided. In simulation, setting $p$ one period too small
    biased the NIE by about 12%, and when $Y$ also anticipated, NDE interval
    coverage fell to .54. Setting it one period too large cost about 1% bias and
    4% precision. The anticipation check in `med2s_diag` detects anticipation
    in $Y$ about 99% of the time but has under 45% power when only $M$
    anticipates, so a clean check does not establish that $p = 0$ is right.

### Placebo window

The defaults `adjgap(1) adjk(3)` use the rows 2–4 periods before adoption.
`med2s_diag`'s placebo grid shows the adjusted b-path across other windows as a
robustness check; it should be stable.

### Covariates

`covars()` (and `covarsm()` for the mediator) enter the first stages. `x()`
enters the a-path and b-path regressions.
