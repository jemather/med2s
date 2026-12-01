# Quick start

The bundled example, `med2s_example.csv`, is a simulated panel with a known
mechanism: 40 states of 5 units each (200 units), 2010–2021. Treatment is
assigned by state; 30 states adopt between 2014 and 2018 and 10 never do. The
true effects on treated rows are $a = 1$, $b = 0.8$, NIE $= 0.8$, NDE $= 0.5$
and Total $= 1.3$. The mediator's ordinary variation relates to the outcome
with slope 0.2, so a naive within-unit slope is pulled well below 0.8. The same
file ships with the Stata, Python and R packages.

=== "Stata"

    ```stata
    net get med2s, from("https://raw.githubusercontent.com/jemather/med2s/main/")
    import delimited using med2s_example.csv, clear asdouble

    med2s_diag, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state)
    med2s, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state)
    med2s_ci, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state) ///
        reps(1000) seed(20261130) saving(draws_m, replace)
    med2s_sens using draws_m
    med2s_report draws_m, labels("m") export(table.csv, replace)
    ```

=== "Python"

    ```python
    import pandas as pd
    from med2s import med2s, med2s_ci, med2s_diag, med2s_sens, med2s_report

    df = pd.read_csv("med2s_example.csv")
    kw = dict(outcome="y", mediator="m", absorb=["unit", "year"], treatment="d",
              cluster="state")
    print(med2s_diag(df, **kw))
    print(med2s(df, **kw))
    ci = med2s_ci(df, **kw, reps=1000, seed=20261130)
    print(ci)
    print(med2s_sens(ci))
    print(med2s_report([ci], labels=["m"]))
    ```

=== "R"

    ```r
    library(med2s)
    d <- read.csv(system.file("extdata", "med2s_example.csv", package = "med2s"))
    args <- list(data = d, yname = "y", mname = "m", treatment = "d",
                 idname = "unit", tname = "year", cluster_var = "state")
    print(do.call(med2s_diag, args))
    print(do.call(med2s, args))
    ci <- do.call(med2s_ci, c(args, n_bootstraps = 1000, seed = 20261130))
    print(ci)
    print(med2s_sens(ci))
    med2s_report(list(ci), labels = "m")
    ```

## What you get

Point estimates from `med2s` on the example (Stata 1.0.0). Python gives the
same numbers to 3e-15 and R to 2e-11 (the precision of its fixest solver):

| | estimate | truth |
|---|---|---|
| Total | 1.4007 | 1.3 |
| NIE | 0.8279 | 0.8 |
| NDE | 0.5727 | 0.5 |
| a | 1.0889 | 1 |
| b (within, placebo-adjusted) | 0.7603 | 0.8 |
| b (within, unadjusted) | 0.4920 | — |

The signal test gives $t_d = 7.20$ over 30 contributing clusters, so the
b-path is identified. The output also notes that the placebo refit dropped 30
singleton rows: the 2014 cohort has four pre-periods, and holding out its
placebo window (2010–2012) leaves each of its units one untreated row (see
[How it works](guide/how-it-works.md#identification-of-the-first-stage)).

With 1,000 bootstrap replications (Stata, seed 20261130) the 95% percentile
intervals are:

| | estimate | 95% CI |
|---|---|---|
| Total | 1.401 | [1.225, 1.579] |
| NIE | 0.828 | [0.622, 1.083] |
| NDE | 0.573 | [0.303, 0.805] |

All three contain the true values. The breakdown share is 0.80: confounding
created by treatment would have to explain 80% of the treatment-induced
mediator–outcome covariance before the NIE interval included zero. Bootstrap
draws come from each language's own random-number generator, so Python and R
intervals with the same seed are different, equally valid sets of replicates.

Next: [the workflow and the design choices to make first](guide/workflow.md).
