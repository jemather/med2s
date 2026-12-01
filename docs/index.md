# med2s

**Mediation in staggered-adoption difference-in-differences.**

med2s splits the effect of a staggered, absorbing binary treatment on an outcome
into an **indirect effect** that runs through a mediator (NIE) and a **direct
effect** (NDE). It is built on the two-stage DiD first stage of Gardner (2021):
the outcome and the mediator are each compared with their own untreated
counterfactual, and the mediator-outcome slope is estimated from within-unit
variation among treated observations, corrected with placebo periods before
adoption.

<div class="grid cards" markdown>

- **Stata** · `net install med2s` · version 1.0.0
  [Install](install.md#stata) · [Command reference](stata/reference.md)
- **Python** · every command · checked against Stata
  [Install](install.md#python) · [API](python/reference.md)
- **R** · every command · checked against Stata
  [Install](install.md#r) · [Guide](r/index.md)

</div>

## What it estimates

With $u^Y$ and $u^M$ the first-stage residuals of the outcome and the mediator
(fitted on untreated rows only):

$$
\text{Total} = \overline{u^Y}_{D=1}, \qquad
a = \overline{u^M}_{D=1} - \overline{u^M}_{D=0}, \qquad
\text{NIE} = a\,b, \qquad \text{NDE} = \text{Total} - \text{NIE}.
$$

The b-path is the within-unit slope of $u^Y$ on $u^M$ among treated rows,
corrected for the mediator's ordinary variation with placebo moments:
$b = (\mathrm{cov}_1 - \mathrm{cov}_0)/(v_1 - v_0)$. See
[How it works](guide/how-it-works.md).

## The workflow

1. **Diagnose:** `med2s_diag` checks anticipation, placebo windows, unit trends,
   joint growth and cluster counts.
2. **Estimate and infer:** `med2s_ci` runs a cluster bootstrap at the level where
   treatment is assigned, 1,000 replications, and saves the draws.
3. **Report:** `med2s_report` builds the results table; `med2s_sens` gives the
   sensitivity to confounding created by treatment.

[Quick start](quickstart.md) runs all of it on the bundled example.

## Status

The methods paper is in preparation. Until it appears, please cite the software
([Citing](citing.md)). The first-stage solver is adapted from
[did2s](https://github.com/kylebutts/did2s_stata) by Kyle Butts (MIT).
