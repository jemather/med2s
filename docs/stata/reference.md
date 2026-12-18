# Stata command reference

The full statement is `help med2s`. This page summarizes syntax, options and
stored results.

## Syntax

```stata
med2s [if] [in], outcome(varname) mediator(varname) absorb(varlist) treatment(varname) [options]

med2s_ci [if] [in], outcome() mediator() absorb() treatment() cluster(varname)
    [options reps(#) seed(#) level(#) dots(#) saving(file[, replace]) nolean]

med2s_diag [if] [in], outcome() mediator() absorb() treatment() cluster()
    [tests(list) gap(numlist) k(numlist) antk(#) minsupp(#) options]

med2s_sens using drawsfile [, share(numlist) pi(numlist) level(#) nobreakdown force]

med2s_report drawsfile [drawsfile ...] [, labels("lab" ...) pi(#) level(#)
    export(file.csv[, replace]) force]
```

## Options

| option | meaning | default |
|---|---|---|
| `absorb(varlist)` | first-stage fixed effects; unit first, time second | required |
| `cluster(varname)` | cluster id: **the level at which treatment is assigned** | |
| `anticipation(#)` | untreated periods before adoption to exclude | 0 |
| `adjust(placebo\|none)` | b-path adjustment | `placebo` |
| `adjgap(#)` | periods between the placebo window and adoption | 1 |
| `adjk(#)` | length of the placebo window | 3 |
| `covars(varlist)` | first-stage covariates for the outcome (and mediator) | |
| `covarsm(varlist)` | first-stage covariates for the mediator | `covars()` |
| `x(varlist)` | covariates in the a- and b-path regressions | |
| `unitvar()`, `timevar()` | unit and period | first and second `absorb()` terms |
| `sigcrit(#\|off)` | one-sided cutoff for $t_d$ | 1.645 |
| `minsignal(#)` | also flag when the signal share is below # | 0 (off) |
| `version(dev\|levels\|both)` | `both` adds the levels b-path as an unadjusted comparison | `dev` |
| `genest(newvar)` | mark the estimation sample | |
| `quietly` | suppress the table | |
| `lean` | skip readouts the bootstrap does not collect (speed only) | |
| `keepsingletons` | keep singleton fixed effects in the first stages | dropped |
| `reps(#)` (`med2s_ci`) | bootstrap replications | 1000 |

`adjust(none)` reports the unadjusted within b-path, which is biased toward
the slope of the mediator's ordinary variation (22–25% median bias in the
simulations). Use it only where the placebo cannot be formed: too few
pre-periods, or treatment that switches off.

## Stored results of `med2s`

| result | meaning |
|---|---|
| `r(total)`, `r(total_se)` | total effect and its naive SE |
| `r(dev_nie)`, `r(dev_nde)` | NIE and NDE (headline) |
| `r(a)`, `r(b_dev)` | a-path; b-path (adjusted under `adjust(placebo)`) |
| `r(a_raw)`, `r(composition)` | levels a-path contrast = a + composition |
| `r(b_dev_unadj)`, `r(dev_nie_unadj)`, `r(dev_nde_unadj)` | unadjusted within b-path and its NIE, NDE |
| `r(b_pl)`, `r(b_pl_se)` | placebo-row slope and its cluster SE |
| `r(mom_c1)`, `r(mom_v1)`, `r(mom_c0)`, `r(mom_v0)` | treated and placebo moments |
| `r(sig_d)`, `r(sig_se)`, `r(sig_t)`, `r(sig_F)`, `r(sig_G)` | signal test: $d$, se, $t_d$, $t_d^2$, clusters |
| `r(lowsignal)`, `r(sshare)` | signal flag; signal share $1 - v_0/v_1$ |
| `r(pl_n)`, `r(pl_total)`, `r(pl_a)` | placebo rows; mean placebo residuals of Y and M |
| `r(pl_adopt_idx)`, `r(real_adopt_idx)`, `r(pl_npre)`, `r(real_npre)` | placebo vs treated composition |
| `r(b_lev)`, `r(lev_nie)`, `r(lev_nde)` | levels comparison (`version(levels\|both)`) |
| `r(N)`, `r(ntreat)`, `r(antic_n)` | estimation rows, treated rows, rows removed by `anticipation()` |
| `r(unid_n)`, `r(pl_unid_n)` | treated and placebo rows dropped as not identified |
| `r(sing_n)`, `r(sing_lost)` | untreated singleton rows dropped; treated rows that lost their counterfactual |
| `r(pl_sing_n)`, `r(pl_sing_lost)` | the same in the placebo refit |
| `r(adjust)`, `r(version)` | options used |

`med2s_ci` stores each quantity *s* with `r(s_bse)`, `r(s_lo)`, `r(s_hi)` and
`r(s_nv)`, plus `r(d_lo1s)` and `r(boot_lowsignal)` (the bootstrap signal
flag), `r(se_ratio)` (analytic over bootstrap se of $d$), `r(nvalid)`
(replications with a Total), `r(nundef)` (replications that ran with $b$
undefined) and `r(nfail)` (replications in which `med2s` failed). The draws
file has one row per replication, with `rc`, `med2s`'s return code in it
(0 = ran). See [undefined replications](../guide/inference.md#undefined-replications).

`med2s_diag` stores `r(ant_*)`, `r(ant_flag)`, `r(placebo)` (matrix),
`r(trend_*)`, `r(trend_flag)`, `r(growth_*)` (including `r(growth_flag)` and `r(growth_dir)`)
and `r(cl_*)`.
