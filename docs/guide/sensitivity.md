# Sensitivity to treatment-induced confounding

The placebo correction removes confounding that exists before and after
adoption. If **treatment itself creates** a confounder of $M$ and $Y$ (it
moves both after adoption), nothing in the data detects it and the NIE is
biased; in simulation, coverage fell to .22.

`med2s_sens` works from the draws saved by `med2s_ci, saving()` without
refitting:

```stata
med2s_sens using draws_m                 // conservative, pi = 0
med2s_sens using draws_m, pi(0 0.3)      // optional proxy-mediator rows
```

## The model

On treated rows $u^M = S + N + C_M$ and $u^Y = b_S S + b_N N + C_Y + e$; on
placebo rows $u^M = N$ and $u^Y = b_N N + e$. $C$ is created by treatment and
uncorrelated with $S$ and $N$. With $\kappa = \mathrm{cov}(C_M, C_Y)$ and
$\nu = \mathrm{var}(C_M)$,

$$b_S = \frac{\mathrm{cov}_1 - \mathrm{cov}_0 - \kappa}{v_1 - v_0 - \nu}.$$

**share** $= \kappa/(\mathrm{cov}_1 - \mathrm{cov}_0)$ is the part of the
treatment-induced M–Y covariance attributed to such confounding; **pi**
$= \nu/(v_1 - v_0)$. The command reports the NIE and its interval across share,
and the **breakdown share**: the smallest share at which the NIE interval
includes zero.

pi = 0 (the default) is exact if the mediator is causal, and conservative if
it is partly a proxy that does not transmit: |NIE| is then understated by a
factor $(1 - \pi)$, while its sign and the breakdown share are unchanged.

At pi = 0 the indirect effect is exactly linear in the share,
NIE(share) $= (1 - \text{share})\cdot$NIE, so a sensitivity plot adds little
beyond the breakdown share and the appendix grid.

## Calibrating language (a suggestion, not a statistical rule)

- Breakdown share below about 0.25: the result is fragile.
- 0.25 to 0.5: moderate.
- Above 0.5: confounding would have to account for most of the co-movement.
