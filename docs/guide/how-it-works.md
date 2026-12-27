# How it works

## First stage

Following the two-stage DiD of Gardner (2021), the outcome $Y$ and the mediator
$M$ are each regressed on the `absorb()` fixed effects (unit and period, plus any
`covars()`) using **untreated rows only**. The residual on every row,

$$u^Y_{it} = Y_{it} - \hat\alpha^Y_i - \hat\lambda^Y_t, \qquad
u^M_{it} = M_{it} - \hat\alpha^M_i - \hat\lambda^M_t,$$

is the variable's deviation from its own counterfactual path. On treated rows,
$u^Y$ carries the total effect and $u^M$ the effect on the mediator.

## Total and the a-path

$$\text{Total} = \overline{u^Y}_{D=1}, \qquad
a = \overline{u^M}_{D=1} - \overline{u^M}_{D=0}.$$

The levels contrast $a_\text{raw}$ (mean $M$ treated minus untreated) is
reported as $a$ + composition: it mixes the treatment effect on $M$ with
adoption-cohort composition.

## The b-path

Among treated rows, $u^M$ contains two kinds of variation: the
**treatment-induced shift** $S$, and the mediator's **ordinary variation** $N$,
which exists before treatment too. A within-unit regression of $u^Y$ on $u^M$
estimates a variance-weighted mix of their slopes, which dilutes (or otherwise
biases) the mediated effect.

`adjust(placebo)`, the default, removes $N$'s part using **pseudo-treated rows**
`adjgap()+1` … `adjgap()+adjk()` periods before adoption (by default 2–4
periods before). Their residuals come from a first stage refitted without them,
so they show the mediator's ordinary variation and its relation to $Y$:

$$b = \frac{\mathrm{cov}_1 - \mathrm{cov}_0}{v_1 - v_0},$$

where $\mathrm{cov}$ and $v$ are within-unit covariances and variances of
$(u^Y, u^M)$, on treated rows (1) and placebo rows (0), each divided by rows
minus units. Confounding present both before and after adoption cancels.
Then NIE $= a\,b$ and NDE $=$ Total $-$ NIE.

## The signal flag

The adjusted b-path is identified only if treatment adds within-unit mediator
variance: $d = v_1 - v_0 > 0$. A pure level shift in $M$ gives $d = 0$, and then
no treated-row product-of-coefficients estimator identifies $b$. med2s tests
this with $t_d = d/\widehat{\mathrm{se}}(d)$ (cluster-robust) against a
one-sided 1.645 and sets `lowsignal` when $t_d$ falls below it.

!!! note "The flag is a label"
    It never drops an estimate, and the bootstrap interval is valid either way.
    Report a flagged mediator as **not identified**, not as a zero.

The signal share $1 - v_0/v_1$ is reported as a fragility descriptive. It does
not shrink with sample size, so a fixed cutoff on it cannot tell an imprecise
estimate from an unidentified one.

With fewer clusters the analytic flag is liberal; see
[Inference](inference.md#small-numbers-of-clusters).

## Identification of the first stage

Each treated row's counterfactual is its unit effect plus its period effect
(plus covariates), fitted on untreated rows. Three screens run, in this order,
in every first stage, including the placebo refit and the diagnostics:

1. **Support.** Rows whose unit or period has no untreated observation at all
   are dropped, as in did2s.
2. **Singletons.** Untreated rows whose unit or period has exactly one
   untreated row are dropped, repeatedly until none is left (the reghdfe
   convention). This does more than adjust degrees of freedom: a singleton row
   is what pins down its unit's effect, so that unit's treated rows lose their
   counterfactual and leave the estimate too. In the placebo refit it can remove
   a whole adoption cohort. The gap rows stay in the refit, so under
   `adjgap` 0 or 1 a cohort with `adjk` + 1 or fewer pre-periods (not counting
   the anticipation window) keeps at most one untreated row per unit once its
   placebo window is held out; it needs `adjk` + 2 to keep its placebo rows.
   The counts are reported (`sing_n`, `sing_lost`, `pl_sing_n`,
   `pl_sing_lost`), and `keepsingletons` (`keep_singletons` in Python and R)
   keeps them.
3. **Connectedness**. If the untreated rows split into
   disconnected groups (for example, units observed only in disjoint windows of
   time) and a treated row's unit lies in one group and its period in another,
   its counterfactual depends on an arbitrary normalization, and so would Total,
   $a$, NIE and NDE. Such rows are dropped and counted (`unid_n`, and
   `pl_unid_n` for placebo rows).

The connectedness screen tests whether each treated row lies in the row space
of the untreated design, so it covers any `absorb()` and `covars()`, at the cost of one
extra solver pass per first stage. Typical staggered panels, with never-treated
or late-adopting units observed throughout, are connected and nothing is
dropped.

??? example "What the screen prevents"
    On a test panel whose untreated rows form two components, the internal
    builds before 1.0.0 returned Total = 1.378 and a = 0.990. Explicit-dummy first stages with
    two different base periods gave 1.537 / 1.112 and 1.688 / 1.237 on the same
    data. The numbers differed only on the 150 treated rows whose unit and period
    lay in different components. With the screen, those rows are dropped and the
    estimate equals every normalization's value on the identified rows (to 1e-8;
    the identification checks in `tests/test_med2s.do`).

## Assumptions

- Parallel trends for $Y$ and for $M$.
- The mediator's ordinary variation, and its relation to $Y$, are the same
  before and after adoption, and the treatment-induced shift is uncorrelated
  with it.
- Placebo rows represent treated rows (their composition is reported).
- Treatment is absorbing.

med2s does **not** correct confounding created by treatment itself (see
[Sensitivity](sensitivity.md)), unmodelled anticipation (set
`anticipation()`; see [Workflow](workflow.md#anticipation)), unit-specific
trends, or a mediator shift and a direct effect that both grow in event time
(see [Diagnostics](diagnostics.md)).
