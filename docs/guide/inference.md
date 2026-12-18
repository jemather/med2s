# Inference and clustering

Adjusted quantities have no analytic standard error. `med2s_ci` resamples
clusters with replacement, gives each resampled copy of a unit its own
identifier, re-runs **every** first stage in each replicate (including the
placebo refits), and reports percentile intervals. Percentile intervals covered
better than normal intervals at low signal. Use 1,000 replications: 200 give
nominal coverage but move interval endpoints by 2–4% of their width.

## Clustering

Cluster at the level at which treatment is assigned (see
[Workflow](workflow.md#cluster-where-treatment-is-assigned)). With clusters at
the right level, coverage was nominal from 20 equal-sized clusters. With
skewed cluster sizes it ran 1–2 points light below about 200 clusters, mostly
in the NDE. Report $G$; `med2s_diag, tests(clusters)` counts clusters, treated
clusters, units and the effective number of clusters.

## Undefined replications

In a replication whose resampled $d = v_1 - v_0$ is zero or negative, the
adjusted b-path, and with it the NIE and NDE, is undefined and stored as
missing. The replication still ran, so this is not an error, and Total and
$a$ are computed as usual. `med2s_ci` counts these replications in a note
under its table (`r(nundef)`), and the *Valid reps* column shows how many
replications each interval uses. The $b$, NIE and NDE percentiles are taken
over the replications in which $b$ is defined, so they condition on $d > 0$
in the resample.

The share of undefined replications grows as $t_d$ falls: none or almost none
at a strong signal, a sizeable fraction near or below the signal cutoff.
More replications do not change that share. A large share means the b-path is
weakly identified; when the signal flag fires, report the mediator as not
identified rather than leaning on its interval.

A replication in which `med2s` fails (for example, a resample that draws no
treated cluster) is marked `x` in the progress dots, stored with its return
code in the draws variable `rc`, counted in `r(nfail)` and left out of every
interval.

## Small numbers of clusters

The analytic $\widehat{\mathrm{se}}(d)$ behind the signal flag ignores
first-stage estimation error. It is accurate from about 700 contributing
clusters (`sig_G`). Below that the flag is liberal in the permissive
direction: it passes an unidentified mediator about 6% of the time at 136
clusters and about 10% at 34, against a nominal 5%; at 34 clusters the
analytic se runs about 10% below the bootstrap.

With fewer than about 100 clusters, read the **one-sided bootstrap bound for
$d$** that `med2s_ci` prints (`d_lo1s`, and `boot_lowsignal`). It is better
behaved (8% at 34 clusters), though still somewhat liberal. A $t(G-1)$
reference was considered and declined, to keep p-values identical to did2s's.

## Reproducibility

Set `seed()`. med2s's own computations never touch the random-number
generator (the identification screen uses a deterministic sequence), so the
bootstrap draws depend only on the seed and the data.
