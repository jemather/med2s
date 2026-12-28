{smcl}
{* *! version 1.1.0  28dec2026 r4}{...}
{* 28dec2026 r4 (branch multimed, review): the unadjusted b's are missing only for collinear mediators, not for an omitted x().}{...}
{* 28dec2026 r3 (branch multimed): mediator() takes a varlist; new section Several mediators. Single-mediator text unchanged.}{...}
{* 27dec2026 r2: Validation: the coverage claim names the NIE, NDE and b intervals (what M1 measured) and adds the total's measured coverage at 25 and 50 units. Help text only.}{...}
{* 27dec2026: Singletons: placebo-refit cohort count corrected to adjk()+1 (was adjgap()+adjk()+1; the gap rows stay in the refit). Help text only.}{...}
{vieweralsosee "did2s (if installed)" "help did2s"}{...}
{viewerjumpto "Syntax" "med2s##syntax"}{...}
{viewerjumpto "Description" "med2s##description"}{...}
{viewerjumpto "Options" "med2s##options"}{...}
{viewerjumpto "Identification" "med2s##identification"}{...}
{viewerjumpto "Anticipation" "med2s##anticipation"}{...}
{viewerjumpto "Inference and clustering" "med2s##inference"}{...}
{viewerjumpto "Weights" "med2s##weights"}{...}
{viewerjumpto "The signal flag" "med2s##signal"}{...}
{viewerjumpto "Diagnostics" "med2s##diag"}{...}
{viewerjumpto "Sensitivity" "med2s##sens"}{...}
{viewerjumpto "Several mediators" "med2s##multimed"}{...}
{viewerjumpto "Examples" "med2s##examples"}{...}
{viewerjumpto "Stored results" "med2s##results"}{...}
{viewerjumpto "Remarks" "med2s##remarks"}{...}
{viewerjumpto "References" "med2s##references"}{...}
{viewerjumpto "Citation" "med2s##citation"}{...}
{title:Title}

{phang}
{bf:med2s} {hline 2} Mediation (natural direct and indirect effects) in
staggered-adoption difference-in-differences, built on the two-stage DiD
first stage


{marker syntax}{...}
{title:Syntax}

{pstd}Point estimates

{p 8 15 2}
{cmd:med2s} {ifin} {weight}{cmd:,}
{opth out:come(varname)} {opth med:iator(varlist)}
{opth abs:orb(varlist)} {opth treat:ment(varname)}
[{it:options}]

{pstd}Cluster-bootstrap inference (what to report)

{p 8 15 2}
{cmd:med2s_ci} {ifin} {weight}{cmd:,}
{opt out:come()} {opt med:iator()} {opt abs:orb()} {opt treat:ment()}
{opth cluster(varname)}
[{it:options} {opt reps(#)} {opt seed(#)} {opt lev:el(#)} {opt dots(#)}
{cmd:saving(}{it:file}[{cmd:, replace}]{cmd:)} {opt nolean}]

{pstd}Diagnostics

{p 8 15 2}
{cmd:med2s_diag} {ifin} {weight}{cmd:,}
{opt out:come()} {opt med:iator()} {opt abs:orb()} {opt treat:ment()}
{opt cluster()}
[{opt tests(list)} {opt gap(numlist)} {opt k(numlist)} {opt antk(#)}
{opt minsupp(#)} {it:options}]

{pstd}Sensitivity to treatment-induced confounding, and the results table

{p 8 15 2}
{cmd:med2s_sens using} {it:drawsfile}
[{cmd:,} {opth share(numlist)} {opth pi(numlist)} {opt lev:el(#)} {opt nobreak:down} {opt force}]

{p 8 15 2}
{cmd:med2s_report} {it:drawsfile} [{it:drawsfile} ...]
[{cmd:,} {opt lab:els("lab" ...)} {opt pi(#)} {opt lev:el(#)}
{cmd:export(}{it:file.csv}[{cmd:, replace}]{cmd:)} {opt force}]

{synoptset 26 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Model}
{synopt:{opth abs:orb(varlist)}}fixed effects for the first stage; unit first, time second{p_end}
{synopt:{opth cluster(varname)}}cluster id; {bf:the level at which treatment is assigned}{p_end}
{synopt:{opt ant:icipation(#)}}untreated periods before adoption to exclude; default {cmd:0}{p_end}
{synopt:{opt adjust(placebo|none)}}b-path adjustment; default {cmd:placebo}{p_end}
{synopt:{opt adjgap(#)}}periods between the placebo window and adoption; default {cmd:1}{p_end}
{synopt:{opt adjk(#)}}length of the placebo window; default {cmd:3}{p_end}
{synopt:{opth cov:ars(varlist)}}first-stage covariates for the outcome (and mediator){p_end}
{synopt:{opth covarsm(varlist)}}first-stage covariates for the mediator; default {cmd:covars()}{p_end}
{synopt:{opth x(varlist)}}covariates in the a- and b-path regressions{p_end}
{synopt:{opth unit:var(varname)}, {opth time:var(varname)}}default to the first and second {cmd:absorb()} terms{p_end}
{syntab:Signal flag}
{synopt:{opt sigcrit(#|off)}}one-sided cutoff for t_d; default {cmd:1.645}{p_end}
{synopt:{opt minsignal(#)}}also flag when the signal share is below #; default {cmd:0} (off){p_end}
{syntab:Reporting}
{synopt:{opt version(dev|levels|both)}}{cmd:both} adds the levels b-path as an unadjusted comparison; default {cmd:dev}{p_end}
{synopt:{opt gen:est(newvar)}}mark the estimation sample{p_end}
{synopt:{opt qui:etly}}suppress the table{p_end}
{synopt:{opt lean}}skip readouts the bootstrap does not collect (speed only){p_end}
{synopt:{opt keepsing:letons}}keep singleton fixed effects in the first stages (dropped by default){p_end}
{synoptline}
{p 4 6 2}
{opt mediator()} takes one variable, or two to nine for a joint decomposition
across channels; see {help med2s##multimed:Several mediators}.{p_end}
{p 4 6 2}
{cmd:pweight}s and {cmd:aweight}s are allowed with {cmd:med2s}, {cmd:med2s_ci} and {cmd:med2s_diag};
they must be constant within each unit. See {help med2s##weights:Weights}.{p_end}


{marker description}{...}
{title:Description}

{pstd}
{cmd:med2s} decomposes the effect of a staggered, absorbing binary treatment
{it:D} on an outcome {it:Y} into an indirect effect through a mediator {it:M}
(NIE) and a direct effect (NDE), within the two-stage DiD framework of
Gardner (2021). Both {it:Y} and {it:M} are residualized on the {cmd:absorb()}
fixed effects fitted on untreated observations only, so the residuals on
treated rows, uY and uM, are deviations from each variable's counterfactual
path.

{p 8 8 2}Total = mean(uY | D = 1){p_end}
{p 8 8 2}a = mean(uM | D = 1) - mean(uM | D = 0){p_end}
{p 8 8 2}NIE = a x b,   NDE = Total - NIE{p_end}

{pstd}
{bf:The b-path.} Among treated rows, uM contains the treatment-induced shift
{it:S} and the mediator's ordinary variation {it:N}, which exists before
treatment too. A regression of uY on uM estimates a variance-weighted mix of
their slopes, which dilutes the mediated effect. {cmd:adjust(placebo)} (the
default) removes {it:N}'s part using pseudo-treated rows {cmd:adjgap()}+1 ..
{cmd:adjgap()}+{cmd:adjk()} periods before adoption, whose residuals come from
a first stage refitted without them:

{p 8 8 2}b = (cov1 - cov0) / (v1 - v0){p_end}

{pstd}
where cov and v are within-unit covariances and variances of (uY, uM) on
treated rows (1) and placebo rows (0). Confounding that is present before and
after adoption cancels. The b-path is always estimated within units.

{pstd}
{bf:Assumptions.} Parallel trends for {it:Y} and for {it:M}; the mediator's
ordinary variation, and its relation to {it:Y}, is the same before and after
adoption; the treatment-induced shift is uncorrelated with it; placebo rows
represent treated rows (composition is reported); treatment is absorbing.
{cmd:med2s} does not correct confounding created by treatment itself (see
{help med2s##sens:sensitivity}), unmodelled anticipation (see
{help med2s##anticipation:anticipation}), unit-specific trends, or a mediator
shift and direct effect that both grow in event time (see
{help med2s##diag:diagnostics}).

{pstd}
{bf:Validation.} In simulations over 25 to 40,000 units the adjusted
estimator is root-N consistent, and its percentile intervals for the NIE, NDE
and b-path cover at nominal rates down to 25 units when the design assumptions
hold. (The simulations ran
with singletons kept, the dev 4.x behaviour, i.e. {opt keepsingletons}.) The total's
interval runs slightly short with few treated units: .935 with 25 units (18
treated) and .922 with 50 units (35 treated), because the bootstrap SE runs
6-8% low there. The failure modes
and what detects each are listed under {help med2s##remarks:Remarks}.


{marker options}{...}
{title:Options}

{phang}
{opt adjust(none)} reports the unadjusted within b-path, which is biased
toward the slope of the mediator's ordinary variation (22-25% median bias in
the simulations). Use it only where the placebo cannot be formed: too few
pre-periods, or treatment that switches off.

{phang}
{opt version(both)} adds {it:b_lev}, the treated-row slope of uY on the
mediator in levels, and the NIE and NDE it implies. It is a comparison, not
an estimator: it is never placebo-adjusted. The a-path is always the
deviation a-path; {it:a_raw} = a + composition is reported because the raw
levels contrast mixes the treatment effect on {it:M} with adoption-cohort
composition.

{phang}
{opt x()} adds covariates to the a-path and b-path regressions. {opt covars()}
and {opt covarsm()} add covariates to the first stages instead.

{phang}
{opt lean} computes only what the bootstrap collects. {cmd:med2s_ci} passes
it to every replicate; {opt nolean} turns it off. Results are identical.

{phang}
{opt reps(#)} defaults to 1000. 200 replicates give nominal coverage but move
interval endpoints by 2-4% of their width; report 1000.


{marker identification}{...}
{title:Identification of the first stage}

{pstd}
Each treated row's counterfactual is its unit effect plus its period effect
(plus covariates), fitted on untreated rows. Three screens run, in order, in
every first stage (including the placebo refit and the diagnostics).

{pstd}
{bf:Support.} Rows whose unit or period has no untreated observation at all
are dropped (as in {cmd:did2s}).

{pstd}
{bf:Singletons.} Untreated rows whose unit or period (any {cmd:absorb()}
term) has exactly one untreated row are dropped, repeatedly until none is
left, following {cmd:reghdfe}. This changes more than degrees of freedom: a
singleton row is what pins down its unit's effect, so the unit's treated rows
lose their counterfactual and leave the estimate too. In the placebo refit it
can remove a whole adoption cohort. The gap rows stay in the refit, so under
{cmd:adjgap(0)} or {cmd:adjgap(1)} a cohort with {cmd:adjk()} + 1 or fewer
pre-periods (not counting the {cmd:anticipation()} window) keeps at most one
untreated row per unit once its placebo window is held out; it needs
{cmd:adjk()} + 2 to keep its placebo rows. {cmd:med2s} reports the rows dropped and the rows that lost
their counterfactual ({cmd:r(sing_n)}, {cmd:r(sing_lost)}, and
{cmd:r(pl_sing_n)}, {cmd:r(pl_sing_lost)} for the placebo refit) and prints a
note. {opt keepsingletons} keeps them, which uses every unit whose
counterfactual is identified.

{pstd}
{bf:Identification.} Rows that are supported but not identified are dropped: this happens when the untreated
rows split into disconnected groups, for example units observed only in
disjoint windows of time, and a treated row's unit lies in one group and its
period in another. Its counterfactual then depends on an arbitrary
normalization, and so would Total, a, NIE and NDE. {cmd:med2s} reports the
number of such rows (treated in {cmd:r(unid_n)}, placebo in
{cmd:r(pl_unid_n)}) and estimates on the identified rows. The check covers
any {cmd:absorb()} and {cmd:covars()} (it tests whether each treated row lies
in the row space of the untreated design) and costs one extra solve per first
stage. Typical staggered panels with never-treated or late-adopting units
observed throughout are connected, and nothing is dropped.


{marker anticipation}{...}
{title:Anticipation}

{pstd}
If units respond before adoption (announcement effects, pre-emptive
behaviour), those periods sit in the untreated sample, the first stage absorbs
part of the early shift into the counterfactual, and the a-path is biased
toward zero by about 10% per anticipated period. No placebo window can repair
this, because the main first stage is where it happens.

{pstd}
{opt anticipation(p)} removes the {it:p} untreated periods before each unit's
adoption from every stage, as the anticipation parameter of Callaway and
Sant'Anna (2021) does, and moves the placebo window back by {it:p}.

{pstd}
{bf:The default is 0, which assumes no anticipation. If adoption could have
been foreseen, set p generously rather than searching for the smallest value
that passes a test.} The costs are lopsided. In simulation, setting p one
period too small biased the NIE by about 12%, and when {it:Y} also
anticipated, NDE interval coverage fell to .54. Setting it one period too
large cost about 1% bias and 4% precision. The anticipation check in
{cmd:med2s_diag} reliably detects anticipation in {it:Y} (about 99%) but has
under 45% power when only {it:M} anticipates, so a clean check does not
establish that p = 0 is right.


{marker inference}{...}
{title:Inference and clustering}

{pstd}
Adjusted quantities have no analytic standard error. {cmd:med2s_ci} resamples
clusters, re-runs every first stage in each replicate and reports percentile
intervals, which covered better than normal intervals at low signal.

{pstd}
{bf:Cluster at the level at which treatment is assigned.} If treatment varies
by region and units are counties, {cmd:cluster(region)}. Resampling below the
assignment level was the largest inference failure in the simulations: NIE
coverage of .29 to .93, never nominal, and worse the more units each
assignment cluster contains. The point estimate does not depend on
{cmd:cluster()}; only the intervals do.

{pstd}
With clusters at the right level, coverage was nominal from 20 equal-sized
clusters. With skewed cluster sizes it ran 1-2 points light below about 200
clusters, mostly in the NDE. Report the number of clusters;
{cmd:med2s_diag, tests(clusters)} counts them.

{marker undefined}{...}
{pstd}
{bf:Undefined replicates.} In a replicate whose resampled d = v1 - v0 is zero
or negative, the adjusted b-path, and with it the NIE and NDE, is undefined
and stored as missing. The replicate still ran: this is not an error, and
Total and a are computed as usual. {cmd:med2s_ci} counts these replicates
({cmd:r(nundef)}) in a note under the table, and the {it:Valid reps} column
shows how many replicates each interval uses. The b, NIE and NDE percentiles
are taken over the replicates in which b is defined, so they condition on
d > 0 in the resample. The share of undefined replicates grows as t_d falls:
none or almost none at a strong signal, a sizeable fraction near or below the
signal cutoff. Running more replicates does not change that share. A large
share means the b-path is weakly identified; when the signal flag fires,
report the mediator as not identified rather than leaning on its interval.

{pstd}
A replicate in which {cmd:med2s} fails (for example, a resample that draws no
treated cluster) is marked {cmd:x} in the progress dots, stored with
{cmd:med2s}'s return code in the draws variable {cmd:rc} (0 = ran), counted
in {cmd:r(nfail)} and left out of every interval.


{marker weights}{...}
{title:Weights}

{pstd}
{cmd:med2s}, {cmd:med2s_ci} and {cmd:med2s_diag} accept {cmd:pweight}s and {cmd:aweight}s, which
are treated alike. A typical use is population weights on state-level data. The
weights change what is estimated: Total, a, NIE and NDE become weighted averages
over the treated rows, so with population weights they describe the average
person rather than the average state.

{pstd}
Weights must be nonnegative and constant within each unit ({opt unitvar()},
by default the first {cmd:absorb()} term); {cmd:med2s} stops with an error
otherwise. A weight that moved after adoption could itself respond to
treatment, so use a fixed value for each unit, such as its population in a
pre-period or base year. Units with weight 0 are left out. {cmd:fweight}s are
not allowed.

{pstd}
Where the weights enter: every first stage, including the placebo refit, is
weighted least squares on the untreated rows. Total, a and the placebo
readouts are weighted means. The within-unit moments use weighted unit means
and weighted sums, divided by sum(w) minus the sum of the unit weights (n
minus the number of units when unweighted). With integer weights, every point
estimate and moment equals the unweighted estimate on the panel in which each
unit is copied w times. The signal SE uses the weighted influence of each row,
summed within clusters. {cmd:med2s_ci} resamples clusters, and each row keeps
its weight. With all weights equal, the results are identical to the
unweighted ones.

{pstd}
The counts {cmd:r(N)}, {cmd:r(ntreat)} and {cmd:r(pl_n)} stay row counts. The
simulation evidence quoted in this help file, including the small-cluster
rates of the signal flag, comes from unweighted panels.
{cmd:med2s_diag} accepts the same weights. The anticipation ATTs are weighted
means of the weighted first-stage residuals, with did2s's weighted
first-stage-corrected SE; the placebo grid re-runs {cmd:med2s} with the
weights; the joint-growth profiles are weighted means and their SEs carry the
weights. The unit-trend statistic still counts each unit once, because it asks
whether units have their own trends and its size was checked that way; its
trend slope and correlation are weighted. The effective number of clusters
uses each cluster's share of the total weight.


{marker signal}{...}
{title:The signal flag}

{pstd}
The adjusted b-path is identified only if treatment adds within-unit mediator
variance: d = v1 - v0 > 0. A pure level shift in {it:M} gives d = 0, and then
no treated-row product-of-coefficients estimator identifies b. {cmd:med2s}
tests this with t_d = d / se(d), se cluster-robust, and sets
{cmd:r(lowsignal)} when t_d is below {opt sigcrit()} (default 1.645, a
one-sided 5% test). The flag labels an estimate; it never drops one, and the
{cmd:med2s_ci} interval does not condition on it. The b, NIE and NDE
percentiles do use only the replicates in which b is defined (see
{help med2s##undefined:undefined replicates}). Report a flagged mediator as
not identified.

{pstd}
The signal share 1 - v0/v1 is reported as a fragility descriptive. It does
not shrink with sample size, so a fixed cutoff on it (the old
{cmd:minsignal(0.3)}) cannot tell an imprecise estimate from an unidentified
one.

{pstd}
{bf:Small numbers of clusters.} The analytic se(d) ignores first-stage
estimation error. It is accurate from about 700 contributing clusters
({cmd:r(sig_G)}). Below that the flag is liberal in the permissive direction,
passing an unidentified mediator about 6% of the time at 136 clusters and
about 10% at 34, against a nominal 5%; at 34 clusters the analytic se(d) runs
about 10% below the bootstrap. With fewer than about 100 clusters, read the
one-sided bootstrap bound for d that {cmd:med2s_ci} prints: it is better
behaved (8% at 34 clusters) though still somewhat liberal.


{marker diag}{...}
{title:Diagnostics}

{pstd}
{cmd:med2s_diag} runs four cheap checks (no bootstrap). {opt tests()} selects
among {cmd:anticipation placebo trend clusters}; the default is all four.
Pass the same {opt anticipation()}, {opt covars()} and {opt x()} as the
estimate.

{phang}
{cmd:anticipation}: pre-adoption ATTs of {it:Y} and {it:M} over the {opt antk()}
(default 2) periods just before adoption, or just before the anticipation
window, each with the did2s first-stage-corrected cluster SE. Flags when either
p < 0.025. A flag means raise {opt anticipation()}; no flag is weak evidence
(see {help med2s##anticipation:anticipation}). Its false-alarm rate is close to
5% except with few, unequal clusters: about 10% at 50 skewed clusters, 6-7%
at 50 equal-sized or 210 skewed clusters.

{phang}
{cmd:placebo}: the adjusted b-path over a grid of windows, {opt gap()}
(default 0 1 2 3) by {opt k()} (default 3). Robustness only: b_adj should be
stable across windows. The table also shows b_pl, the slope of uY on uM on the
placebo rows, with the unadjusted treated-row b for comparison: b_pl near 0
means ordinary mediator variation does not move Y and the adjustment
disattenuates; b_pl near the treated b means it does, and the adjustment
changes little. The headline window is starred; {cmd:r(placebo)} also holds
each window's SE, signal share, adoption index and pre-periods.

{phang}
{cmd:trend}, the {bf:unit-trend test}: tests for unit-specific linear trends in the untreated
first-stage residuals of {it:M} (the gate) and {it:Y}, and reports the slope
beta of the units' {it:Y} trends on their {it:M} trends. Trends in {it:M}
attenuate the adjusted b-path toward beta while the signal flag stays silent;
in simulation b fell from 0.80 to 0.33 at strong trends with the flag off and
the test firing in every panel. With one unit per cluster it uses an F reference;
when clusters contain several units (treatment assigned to groups) it uses a
cluster-robust t(G-1), because shocks shared within a cluster make the units'
trends move together. Settle {opt anticipation()} first: unmodelled
anticipation looks like a unit trend and trips the test.

{phang}
{cmd:trend}, the {bf:joint-growth test}: the event-time profiles of the
a-path (mean uM on treated rows at each event time) and of the residual
direct effect (the same for uY, minus b times the a-path), over event times
where at least {opt minsupp()} (default 0.5) of the event-time-0 units are
still observed. Each profile's linear slope over event time is tested
two-sided with the did2s first-stage-corrected cluster SE: the profiles are an
event study of the first-stage residuals, and the slope is a fixed contrast of
its coefficients. {cmd:r(growth_flag)} is set when both slopes have p < 0.05.
{p_end}
{pmore}
Why both: the within b-path is a slope of uY on uM across treated rows. If the
mediator shift and the direct effect both change with event time, uM and uY
drift together inside each treated unit for a reason other than transmission,
and b absorbs the drift. Either one changing alone produces no such
covariance and did not bias the estimator in simulation; both together biased
the NIE by about +7% when the shift grew 10% and the direct effect 15% per
period, and by about +24% at twice those rates. {cmd:r(growth_dir)} is the
predicted direction of the b-path bias, the sign of (a-slope x direct-effect
slope). The flag detects the condition, not its size in your data: report it
as a limitation. The direct-effect slope's SE includes the sampling
error of b (delta method), which matters when the mediator shift grows
quickly; {cmd:r(growth_nde_se_fixed)} is the SE without it.
{p_end}

{phang}
{cmd:clusters}: number of clusters, clusters with treated rows, units, and the
effective number of clusters 1/HHI of row shares.

{pstd}
The analytic references were checked by simulation: on unclustered designs
from 50 to 3,000 units and 10 to 24 periods their false-alarm rates were
3-7%, and their power matched the simulation-calibrated thresholds used in
developing the method. Under clustered assignment (20 to 210 clusters, shared
cluster-by-year shocks) the cluster-robust unit-trend test raised 2-4% false alarms, a
little below 5% and so on the safe side, where the unit-level F had raised
13-15%. Its power there stayed high: 84% at 210 clusters against weak trends,
99-100% against moderate ones.


{marker sens}{...}
{title:Sensitivity to treatment-induced confounding}

{pstd}
If treatment creates a confounder of {it:M} and {it:Y} (it moves both after
adoption), nothing in the data detects it and the NIE is biased; in
simulation, coverage fell to .22. {cmd:med2s_sens} works from the draws saved
by {cmd:med2s_ci, saving()} without refitting. {it:share} is the part of the
treatment-induced M-Y covariance attributed to such confounding; the command
reports the NIE and its interval across {it:share} and the {bf:breakdown share}
at which the interval first includes zero. {it:pi} = 0 (default) is exact if
the mediator is causal and conservative if it is partly a proxy that does not
transmit. {cmd:med2s_report} builds the main table across mediators: total,
NIE and NDE with their intervals, t_d and the breakdown share, with weighted
runs starred. {cmd:r(table)} and {cmd:export()} also carry the signal share.


{marker multimed}{...}
{title:Several mediators}

{pstd}
Give {opt mediator()} two or more variables (at most 9) when treatment may work
through more than one channel and you want to know how much runs through
each, for example a tax that changes both a product's price and where it is
sold. Every command takes the list: {cmd:med2s}, {cmd:med2s_ci},
{cmd:med2s_diag}, {cmd:med2s_sens} and {cmd:med2s_report}. With one variable
nothing changes.

{pstd}
{bf:Do not run med2s once per mediator and add up the results.} Each
single-mediator b-path picks up the effects of the other mediators whose
treatment-induced shifts move with it, so the sum counts the same effect more
than once. In simulation the summed NIE was 45% to 71% too large when the two
mediators' shifts were correlated .5 to .8, and 44% to 87% too large when one
mediator caused the other. The separate runs raised no flag in those cases.

{pstd}
{bf:What is estimated.} Everything that does not involve the b-path stays as
for one mediator: one first stage for {it:Y} and one for each mediator, on the
untreated rows; one estimation sample, the rows complete on {it:Y} and on every
mediator; the total effect; and an a-path for each mediator, a_k, the
treatment's total effect on M_k. The b-path becomes a joint, placebo-adjusted
regression:

{p 8 8 2}b = (V1 - V0)^-1 (c1 - c0){p_end}

{pstd}
where V is the within-unit covariance matrix of the mediators' first-stage
residuals and c is the vector of their covariances with uY, on treated rows (1)
and placebo rows (0), as for one mediator. Each b_k is M_k's effect on {it:Y}
holding the other mediators fixed. NIE_k = a_k x b_k is the effect through
mediator k, NIE = sum of the NIE_k, and NDE = Total - NIE. With one mediator
this is exactly {cmd:med2s}.

{pstd}
{bf:When one mediator affects another.} The joint NIE is valid whether or not
the mediators affect each other, because each a_k is the treatment's total
effect on M_k. The split is path-specific: if M1 affects M2, the part of M1's
effect that runs through M2 is credited to M2, and NIE_1 covers only M1's
direct path to {it:Y}. {cmd:med2s} does not estimate sequential (ordered)
mediation. In simulations with M1 -> M2 the joint estimator recovered every b
and NIE_k to within .01. M1's total indirect effect (its own path plus the path
through M2) is what single-mediator {cmd:med2s} on M1 alone estimates, but only
when the two mediators' treatment-induced shifts are otherwise uncorrelated.
{opt x()} is not a way to add a mediator: it enters the a-path regression,
where a treatment-affected variable is a bad control, and the b-path in levels
without a first stage of its own.

{pstd}
{bf:Assumptions.} Every single-mediator assumption holds for every mediator,
and one becomes stronger: each mediator's treatment-induced shift must be
uncorrelated with every mediator's ordinary variation, not only its own (the
shift in price must not move with the ordinary ups and downs of availability).
No diagnostic detects a violation. In simulation, a correlation of M1's shift
with M2's ordinary variation halved b1, made the NIE 36% too small and the NDE
80% too large, and neither the signal flags nor any diagnostic reacted. Like
treatment-induced confounding, it has to be argued from the setting. The
mediators' ordinary variation may relate to {it:Y} with any slopes, different
for each mediator: they cancel, as for one mediator.

{pstd}
{bf:Identification and the two signal flags.} b is computed only when V1 - V0
is positive definite (with one mediator, d = v1 - v0 > 0). Two flags label the
estimate; like t_d, they never drop one.
{p_end}
{phang2}
The {bf:joint flag} tests the smallest eigenvalue of V1 - V0, t = lambda_min/se,
against {opt sigcrit()} ({cmd:r(sig_lam_t)}, {cmd:r(lowsignal)}). If it fires,
the joint NIE is not identified from these data.
{p_end}
{phang2}
The {bf:per-mediator flags} test each mediator's own signal, its excess
variance after netting out the other mediators' (the Schur complement
1/[(V1 - V0)^-1]_kk; {cmd:r(sig_t_}{it:k}{cmd:)}, {cmd:r(lowsignal_}{it:k}{cmd:)}).
{bf:If mediator k's flag fires, drop it and re-estimate.} A mediator without a
signal of its own also corrupts the others' estimates: in simulation, when M2
had none, M1's flag fired in 57-69% of panels although M1 was fine, and with
three mediators the others' flags fired in 56-65%.
{p_end}
{pstd}
Where the quantity they test is truly zero, the flags fail to fire in 4-9% of
panels (5-6% from 1,000 units); like t_d, they are somewhat liberal in small
samples. Their analytic SEs matched the simulation spread to within about 5%
from 200 units and ran 10-25% low at 50 units. If the mediators' shifts are
nearly collinear (one factor drives them all), the joint flag fires and the
separate b_k are not meaningful: report one mediator, or reconsider the split.

{pstd}
{bf:Inference.} {cmd:med2s_ci} runs the same cluster bootstrap and reports
percentile intervals for Total, NIE, NDE and each mediator's a, b and NIE. A
replicate in which V1 - V0 is not positive definite has no b; it is left out
of the b and NIE intervals and counted in {cmd:r(nundef)}. Many such
replicates mean a weak signal. In simulation (1,000 panels per setting) the
intervals for the NIE, NDE, each b_k and each NIE_k covered .940-.987 in every
setting run, from 20 to 1,000 clusters (14 treated at the smallest). The
intervals for each a_k and the total covered .909-.939 in several settings
below 136 clusters and .939-.961 from 136 up; the same shortfall in the total
belongs to single-mediator {cmd:med2s_ci} (see Validation under
{help med2s##description:Description}).

{pstd}
{bf:How many mediators the data can carry.} Every added mediator needs its own
signal, so precision falls quickly. In a simulated design shaped like a
state-policy panel (50 clusters, 18 treated, 28 periods), two mediators were
barely informative (the joint flag fired in 45% of panels; the median NIE
interval was 6.7 wide for a true NIE of 1.1) and three were not usable (72%;
13.2 wide). With 136 clusters of 10 units (95 treated clusters, 16 periods)
and the same signal strength, two mediators gave a median NIE interval of .36
and no flags. Start with the mediator you care most about; add others only
when the per-mediator flags stay quiet and the intervals stay usable.

{pstd}
{bf:Diagnostics.} {cmd:med2s_diag} runs every check jointly: anticipation for
{it:Y} once and for each mediator; the placebo grid of the joint b; the
unit-trend test for each mediator; and a joint-growth test for each mediator,
its a-path slope against the slope of the joint NDE (whose SE carries the
sampling error of the whole vector b). Each problem flags on the variable that
has it. False alarms in simulation were 2-3% per variable for the anticipation
check, 5-6% for the unit-trend test and about 1% for the joint-growth test.
With a problem placed in M2 only:
{p_end}
{p2colset 9 44 46 2}{...}
{p2col:{bf:problem in M2}}{bf:what it does; what fires}{p_end}
{p2line}
{p2col:unit-specific trend}b2 -35%, b1 +11%; NIE2 -36%, NIE1 +11%, NIE only -2% to -3%; M2's unit-trend test, 100% (M1's stays at its 5% size){p_end}
{p2col:one period of anticipation}NIE2 -29% (through a2), NIE -7% to -8%, b unaffected; the check on M2 (95-100%) and on Y (35% at 200 units, 97% at 1,000){p_end}
{p2col:shift and direct effect grow}NIE +4-5%, NIE2 +28%, NIE1 -9%, NDE -6%; M2's joint-growth test, .92 at 200 units, 1.00 at 1,000{p_end}
{p2col:M1's shift tied to M2's variation}NIE -36%, NDE +80%; nothing fires (see Assumptions){p_end}
{p2line}
{pstd}
A trend or growth in one mediator damages the split much more than the total,
and a flag on mediator k points at mediator k. The joint-growth test detected
growth better than per-mediator runs did (.92 against .79 at 200 units).

{pstd}
{bf:Sensitivity.} {cmd:med2s_sens} works from {cmd:med2s_ci}'s draws, as for
one mediator. share_k is the part of mediator k's treatment-induced covariance
with {it:Y} that comes from a confounder created by treatment; the confounding
is removed in the joint regression, so a confounder of one mediator also moves
the other mediators' b-paths. Only {it:pi} = 0 is available: every mediator is
assumed causal ({opt pi()} is refused). It reports the NIE, NDE and each NIE_k
along a common share; the {bf:joint breakdown share}, the smallest common share
at which the NIE interval contains 0 (report this as the headline); and a
{bf:breakdown share per mediator}, the smallest share_k (the others at 0) at
which NIE_k's interval contains 0, read as "how much confounding of M_k alone
would erase NIE_k". With correlated mediators, removing confounding from one
can push another's estimate past 0 and out the other side, so that search
scans [0, 1] in steps of .01 before bisecting. In simulation, with a confounder
of one mediator or of both (true shares about .19-.21), every interval at the
true shares (NIE, NDE, each NIE_k and b_k) covered .941-.958; without the
correction, NIE coverage fell to .03-.70, and a confounder of M1 alone also
lowered NIE_2's coverage to .49-.84.

{pstd}
{bf:The results table.} {cmd:med2s_report} gives each model (draws file) a
joint row (Total, NIE and NDE with intervals, the joint t and the joint
breakdown share) and a row per mediator (NIE_k with its interval, t_k, the
signal share and its own breakdown share). If the joint flag fires, the
model's NIE and NDE show as not identified; if only a mediator's flag fires,
its row says to drop it and re-estimate; {opt force} shows them anyway. Files
with one mediator and files with several cannot share a table.

{pstd}
{bf:Not available with several mediators:} {cmd:version(levels|both)},
{opt minsignal()} and {opt pi()} other than 0.

{pstd}
{bf:Checklist.} (1) Argue that each mediator's treatment-induced shift is
uncorrelated with every mediator's ordinary variation; nothing in the data
checks it. (2) Fit the joint model, not one model per mediator. (3) Read the
flags: if the joint flag fires, the joint NIE is not identified; if a
per-mediator flag fires, drop that mediator and re-estimate. (4) Run
{cmd:med2s_diag}, with {opt anticipation()} set generously. (5) Bootstrap at
the assignment level; report G and {cmd:r(nundef)}. (6) Read NIE_k as
path-specific. (7) Run {cmd:med2s_sens} and report the joint breakdown share.

{pstd}Example: price and availability as two channels of a tax{p_end}
{phang2}{cmd:. med2s, outcome(sales) mediator(price avail) absorb(county year) treatment(taxed) cluster(state)}{p_end}
{phang2}{cmd:. med2s_diag, outcome(sales) mediator(price avail) absorb(county year) treatment(taxed) cluster(state)}{p_end}
{phang2}{cmd:. med2s_ci, outcome(sales) mediator(price avail) absorb(county year) treatment(taxed) cluster(state) seed(20261228) saving(draws_pa, replace)}{p_end}
{phang2}{cmd:. med2s_sens using draws_pa}{p_end}
{phang2}{cmd:. med2s_report draws_pa, labels("Price + availability")}{p_end}

{pstd}
{bf:Stored results with several mediators.} Joint values keep their names:
{cmd:r(total)}, {cmd:r(dev_nie)}, {cmd:r(dev_nde)}, {cmd:r(dev_nie_unadj)},
{cmd:r(N)}, {cmd:r(ntreat)}, {cmd:r(pl_n)}, {cmd:r(sig_G)}, {cmd:r(lowsignal)}
(the joint flag) and the counts. New: {cmd:r(K)}, {cmd:r(mediator)},
{cmd:r(pd)} (1 when b is defined), {cmd:r(sig_lam)} {cmd:r(sig_lam_se)}
{cmd:r(sig_lam_t)}, and the matrices {cmd:r(S1)} {cmd:r(S0)} {cmd:r(c1)}
{cmd:r(c0)}. Per mediator, with its position {it:k} in {opt mediator()}
appended: {cmd:r(a_}{it:k}{cmd:)} {cmd:r(b_dev_}{it:k}{cmd:)}
{cmd:r(dev_nie_}{it:k}{cmd:)} {cmd:r(b_dev_unadj_}{it:k}{cmd:)}
{cmd:r(sig_t_}{it:k}{cmd:)} {cmd:r(lowsignal_}{it:k}{cmd:)}
{cmd:r(sshare_}{it:k}{cmd:)} and the like. The single-mediator names
{cmd:r(a)}, {cmd:r(b_dev)}, {cmd:r(sig_t)}, {cmd:r(sig_d)} and the moments
{cmd:r(mom_*)} are not returned. The unadjusted b's are missing when the
mediators are collinear among the treated rows (for example an exactly
collinear pair); an {cmd:x()} variable that {cmd:areg} omits (for example one
constant within unit) is left out, as with one mediator.
{cmd:med2s_ci} stores {it:s}, {it:s}{cmd:_bse}, {it:s}{cmd:_lo}, {it:s}{cmd:_hi}
and {it:s}{cmd:_nv} for {it:s} in {cmd:total dev_nie dev_nde a_}{it:k}
{cmd:b_dev_}{it:k} {cmd:dev_nie_}{it:k}. {cmd:med2s_diag} returns {it:Y}'s and
the joint values once and each mediator's with {cmd:_}{it:k} appended (for
example {cmd:r(ant_a_p_2)}, {cmd:r(trend_m_p_1)}, {cmd:r(growth_flag_2)});
{cmd:r(placebo)} has columns gap k N t_lam nie b_1 ... b_K. {cmd:med2s_sens}
returns {cmd:r(sens)}, {cmd:r(breakdown)}, {cmd:r(breakdown_share)} and
{cmd:r(breakdown_share_}{it:k}{cmd:)}.


{marker examples}{...}
{title:Examples}

{pstd}Counties within media markets, treatment assigned by market:{p_end}
{phang2}{cmd:. med2s, outcome(y) mediator(m) absorb(county year) treatment(d) cluster(dma)}{p_end}
{phang2}{cmd:. med2s_diag, outcome(y) mediator(m) absorb(county year) treatment(d) cluster(dma)}{p_end}
{phang2}{cmd:. med2s_ci, outcome(y) mediator(m) absorb(county year) treatment(d) cluster(dma) reps(1000) seed(20260922) saving(draws_m, replace)}{p_end}
{phang2}{cmd:. med2s_sens using draws_m}{p_end}
{phang2}{cmd:. med2s_report draws_m1 draws_m2, labels("Posts" "Comments") export(table.csv, replace)}{p_end}

{pstd}The bundled example (download it with {cmd:net get med2s}):{p_end}
{phang2}{cmd:. import delimited using med2s_example.csv, clear asdouble}{p_end}
{phang2}{cmd:. med2s, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state)}{p_end}

{pstd}Adoption announced a year ahead:{p_end}
{phang2}{cmd:. med2s_ci, outcome(y) mediator(m) absorb(county year) treatment(d) cluster(dma) anticipation(2) seed(1)}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}{cmd:med2s} stores in {cmd:r()}:{p_end}
{synoptset 22 tabbed}{...}
{synopt:{cmd:r(total)} {cmd:r(total_se)}}total effect and its naive SE{p_end}
{synopt:{cmd:r(dev_nie)} {cmd:r(dev_nde)}}NIE and NDE (headline){p_end}
{synopt:{cmd:r(a)} {cmd:r(b_dev)}}a-path; b-path (adjusted under {cmd:adjust(placebo)}){p_end}
{synopt:{cmd:r(a_raw)} {cmd:r(composition)}}levels a-path contrast = a + composition{p_end}
{synopt:{cmd:r(b_dev_unadj)} {cmd:r(dev_nie_unadj)} {cmd:r(dev_nde_unadj)}}unadjusted within b-path and its NIE, NDE{p_end}
{synopt:{cmd:r(b_pl)} {cmd:r(b_pl_se)}}placebo-row slope and cluster SE{p_end}
{synopt:{cmd:r(mom_c1)} {cmd:r(mom_v1)} {cmd:r(mom_c0)} {cmd:r(mom_v0)}}treated and placebo moments{p_end}
{synopt:{cmd:r(sig_d)} {cmd:r(sig_se)} {cmd:r(sig_t)} {cmd:r(sig_F)} {cmd:r(sig_G)}}signal test: d, se, t_d, t_d^2, clusters{p_end}
{synopt:{cmd:r(lowsignal)} {cmd:r(sshare)}}signal flag; signal share 1 - v0/v1{p_end}
{synopt:{cmd:r(pl_n)} {cmd:r(pl_total)} {cmd:r(pl_a)}}placebo rows; mean placebo residuals of Y and M{p_end}
{synopt:{cmd:r(pl_adopt_idx)} {cmd:r(real_adopt_idx)} {cmd:r(pl_npre)} {cmd:r(real_npre)}}placebo vs treated composition{p_end}
{synopt:{cmd:r(b_lev)} {cmd:r(lev_nie)} {cmd:r(lev_nde)}}levels comparison ({cmd:version(levels|both)}){p_end}
{synopt:{cmd:r(N)} {cmd:r(ntreat)} {cmd:r(antic_n)}}estimation rows, treated rows, rows removed by {cmd:anticipation()}{p_end}
{synopt:{cmd:r(unid_n)} {cmd:r(pl_unid_n)}}treated and placebo rows dropped as not identified (see {help med2s##identification:identification}){p_end}
{synopt:{cmd:r(sing_n)} {cmd:r(sing_lost)}}untreated singleton rows dropped; treated rows that lost their counterfactual with them{p_end}
{synopt:{cmd:r(pl_sing_n)} {cmd:r(pl_sing_lost)}}the same in the placebo refit (placebo rows lost){p_end}
{synopt:{cmd:r(adjust)} {cmd:r(version)}}options used{p_end}
{synopt:{cmd:r(wtype)} {cmd:r(wexp)}}weight type and expression (empty when unweighted){p_end}

{pstd}{cmd:med2s_ci} stores each quantity {it:s} with {cmd:r(}{it:s}{cmd:_bse)},
{cmd:r(}{it:s}{cmd:_lo)}, {cmd:r(}{it:s}{cmd:_hi)} and {cmd:r(}{it:s}{cmd:_nv)},
plus {cmd:r(d_lo1s)} and {cmd:r(boot_lowsignal)} (the bootstrap signal flag),
{cmd:r(se_ratio)} (analytic over bootstrap se of d), {cmd:r(nvalid)}
(replicates with a Total), {cmd:r(nundef)} (replicates that ran with b
undefined) and {cmd:r(nfail)} (replicates in which {cmd:med2s} failed). The
draws file holds one row per replicate, with {cmd:rc}, {cmd:med2s}'s return
code in it.{p_end}

{pstd}{cmd:med2s_diag} stores {cmd:r(ant_*)}, {cmd:r(ant_flag)},
{cmd:r(placebo)} (matrix), {cmd:r(trend_*)}, {cmd:r(trend_flag)}, {cmd:r(growth_*)} and
{cmd:r(cl_*)}. The joint-growth test: {cmd:r(growth_a_slope)} {cmd:r(growth_a_se)}
{cmd:r(growth_a_z)} {cmd:r(growth_a_p)} and the same for {cmd:growth_nde_}; {cmd:r(growth_flag)}
(both p < 0.05); {cmd:r(growth_dir)} (+1 upward, -1 downward predicted b bias);
{cmd:r(growth_ne)} event times used; {cmd:r(growth_G)} clusters; the growth rates
{cmd:r(growth_a_rate)} {cmd:r(growth_nde_rate)} (slope over |profile mean|); and
{cmd:r(growth_esdiff)}, an internal check that the event-study slopes equal the
profile slopes (about 1e-12); {cmd:r(growth_b_se)} (the SE of b used in the
delta-method term), {cmd:r(growth_nde_se_fixed)}, {cmd:r(growth_nde_bcov)} and
{cmd:r(growth_bdiff)} (b as rebuilt for that term, against the estimate).{p_end}


{marker remarks}{...}
{title:Remarks: failure modes and what catches them}

{p2colset 5 36 38 2}{...}
{p2col:{bf:failure}}{bf:detected by / remedy}{p_end}
{p2line}
{p2col:mediator shifts only in level}signal flag; report "not identified"{p_end}
{p2col:anticipation}{cmd:med2s_diag} anticipation check (weak for M only); {cmd:anticipation()}, set generously{p_end}
{p2col:unit-specific trends in M}{cmd:med2s_diag} unit-trend test; report as a limitation{p_end}
{p2col:direct effect and shift both growing}{cmd:med2s_diag} joint-growth test; report as a limitation{p_end}
{p2col:treatment-induced M-Y confounding}undetectable; {cmd:med2s_sens}{p_end}
{p2col:clustering below assignment}by design; {cmd:cluster()} at the assignment level{p_end}
{p2col:few or unequal clusters}report G; bootstrap signal bound below ~100; anticipation check liberal{p_end}
{p2col:disconnected fixed effects}unidentified rows dropped and counted, {cmd:r(unid_n)}{p_end}
{p2col:singleton fixed effects}dropped and counted, {cmd:r(sing_n)}, {cmd:r(pl_sing_n)}; {opt keepsingletons}{p_end}
{p2col:mediators run one at a time}double counting; one joint model, {help med2s##multimed:Several mediators}{p_end}
{p2col:a mediator without its own signal}per-mediator flag; drop it and re-estimate{p_end}
{p2line}

{pstd}
{bf:Installation.} All programs autoload. The Mata code (med2s.mata, adapted
from {cmd:did2s}) loads itself on first use; {cmd:did2s} is not required. To
reload after replacing files, type {cmd:discard}.

{pstd}
{bf:Version history.} {bf:1.0.0} (30 November 2026) is the first public
release. It equals the last internal build (dev 4.3) plus: the
identification screen and the singleton rule above (dev 4.x kept singletons;
{opt keepsingletons} restores that); a fix to {cmd:r(sig_F)}, which dev 4.x
returned as -t_d^2 when t_d < 0; and a fix to the joint-growth test, which tagged each event
time on its first row in sort order, so an event time whose first row had been
screened out was dropped. Earlier internal builds: dev 4.0 (first package build), dev
4.1 (cluster-aware unit-trend test), dev 4.1.1 (string {cmd:cluster()} ids), dev 4.2 (the joint-growth
profiles become a test with corrected SEs), dev 4.3 (sampling error of b in the
direct-effect slope's SE). Removed before 1.0.0: {cmd:bpath()} (always
within), {cmd:cohort}, {cmd:diagnose}, {cmd:trim()}; in {cmd:med2s_diag}, the
gate, ratio, cohort, permwin and negctrl tests.


{marker references}{...}
{title:References}

{phang}
Butts, K., and J. Gardner. 2022. did2s: Two-stage difference-in-differences.
{it:The R Journal} 14(3): 162-173.

{phang}
Callaway, B., and P. H. C. Sant'Anna. 2021. Difference-in-differences with
multiple time periods. {it:Journal of Econometrics} 225(2): 200-230.

{phang}
Gardner, J. 2021. Two-stage differences in differences. Working paper,
arXiv:2207.05943.


{marker citation}{...}
{title:Citation}

{pstd}
The methods paper is in preparation. Until it appears, please cite the
software:

{phang}
Matherly, T. 2026. med2s: Mediation in staggered-adoption
difference-in-differences. Version 1.0.0.
{browse "https://github.com/jemather/med2s"}.


{title:Author}

{pstd}
Ted Matherly, University of Oklahoma
({browse "https://github.com/jemather/med2s":github.com/jemather/med2s}).
The first-stage Mata is adapted from {cmd:did2s} by Kyle Butts (MIT License).
{p_end}
