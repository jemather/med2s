*------------------------------------------------------------------------------
* example.do  --  med2s 1.0.0 recommended workflow on the bundled example
*   net install med2s, from("https://raw.githubusercontent.com/jemather/med2s/main/") replace
*   net get med2s, from("https://raw.githubusercontent.com/jemather/med2s/main/")
*   do example.do
*------------------------------------------------------------------------------
import delimited using med2s_example.csv, clear asdouble

* 1. Diagnostics first: anticipation, placebo windows, trends, cluster counts
med2s_diag, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state)

* 2. Point estimates (true: a = 1, b = .8, NIE = .8, NDE = .5, Total = 1.3)
med2s, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state)

* 3. Inference: cluster bootstrap at the assignment level, 1000 reps, saved draws
med2s_ci, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state) ///
    reps(1000) seed(20261130) saving(med2s_example_draws, replace)

* 4. Sensitivity to treatment-induced confounding, and the results table
med2s_sens using med2s_example_draws
med2s_report med2s_example_draws, labels("m") export(med2s_example_table.csv, replace)
