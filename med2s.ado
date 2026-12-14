*! med2s 1.1.0  2026-12-14  did2s-based mediation for staggered-adoption DiD
*  1.1.0  Weights: [pweight|aweight], treated alike. They must be constant
*         within each unit (unitvar(), default the first absorb() term) and
*         nonnegative; units with weight 0 are left out. Every first stage is
*         weighted least squares on the untreated rows; Total, a and the
*         placebo readouts are weighted means; the b-path moments and the
*         signal test are weighted (see _med2s_pmom, _med2s_sigse). With all
*         weights equal the results equal the unweighted ones. Returns
*         r(wtype), r(wexp). Counts (N, ntreat, pl_n) stay row counts.
*         The weight rules live in _med2s_wcheck (shared with med2s_diag).
*  1.0.0  First public release (= internal dev 4.3 plus the following).
*         Identification screen: treated and pseudo-treated rows whose
*         counterfactual the untreated rows do not identify are dropped by
*         med2s_firststage; the counts are returned as r(unid_n) and
*         r(pl_unid_n) and noted in the output. r(sig_F) is t_d^2 (dev 4.x
*         returned -t_d^2 when t_d < 0: macro expansion of `t'^2).
*         Singletons are dropped by default (reghdfe convention, to a fixed
*         point, in every first stage including the placebo refit), counted
*         in r(sing_n) r(sing_lost) r(pl_sing_n) r(pl_sing_lost) and noted;
*         keepsingletons keeps them (dev 4.x behaviour).
*  dev 4.1.1  rows with a missing cluster() id (numeric . or "") are dropped.
*
* PACKAGE HISTORY (estimator revisions r1-r3.8 were the do-file med2s.do;
* internal package builds were numbered 4.0-4.3 before the 1.0.0 release)
*   dev 4.0 (2026-09-22) First package build. Estimates are unchanged from
*       med2s.do r3.8 under its validated spec; what changed is the interface:
*       - DEFAULTS are the validated headline spec: adjust(placebo) with the
*         within b-path. r3.8's defaults were bpath(fi) adjust(none).
*       - bpath() removed: the b-path is always within-unit. adjust(placebo)
*         already required it (r3.2); fi and none survived only as unadjusted
*         comparisons, and their factorial results are frozen. bpath(within)
*         is still accepted and ignored so old scripts run.
*       - version() default dev (was both); version(levels|both) keeps the
*         levels b-path as an UNADJUSTED comparison. A/B aliases removed.
*       - removed: cohort (and cwminrows/cwminunits), b_none, b_between,
*         b_within_et, fi_slope, the spec-suffixed b_unadj_* / b_adj_* /
*         b_pl_* / sshare_* returns (b_dev_unadj, b_dev, b_pl, sshare carry
*         the within values), diagnose, trim().
*       - Mata vendored from did2s absorb() v0.12 (med2s.mata): did2s is no
*         longer required. Programs live in same-named ado files, so every
*         command autoloads.
*       Equivalence to r3.8 is tested in test_med2s_pkg_r40.do.
*
* ESTIMANDS
*   uY, uM = did2s first-stage residuals (fit on untreated rows, absorb() FE).
*   Total = mean(uY | D=1).  a = mean(uM | D=1) - mean(uM | D=0).
*   NIE = a * b,  NDE = Total - NIE.
*
* b-PATH: within-unit slope of uY on uM among treated rows, adjusted by the
*   placebo-moment correction (adjust(placebo), default):
*       b_S = (cov1 - cov0) / (v1 - v0)
*   cov1, v1 from treated rows; cov0, v0 from pseudo-treated rows adjgap+p+1 ..
*   adjgap+p+adjk periods before adoption (p = anticipation()), whose
*   residuals come from a first stage refit without them. Identified only when
*   d = v1 - v0 > 0: t_d = d/se(d) (cluster-robust) below sigcrit() flags
*   lowsignal. The flag labels an estimate; it never drops one.
*   ASSUMES: (i) the mediator's ordinary variation and its relation to Y are
*   the same pre and post; (ii) the treatment-induced shift is uncorrelated
*   with it; (iii) placebo rows represent treated rows; (iv) similar
*   first-stage error in both. DOES NOT FIX: confounding created by treatment
*   (med2s_sens), anticipation left unmodelled (anticipation()), unit trends
*   (med2s_diag, tests(trend)).
*   adjust(none) reports the unadjusted within b-path, which is diluted by the
*   mediator's ordinary variation; use it only where the placebo cannot run.
*   Adjusted quantities have no naive SE; inference is med2s_ci.
*------------------------------------------------------------------------------
program define med2s, rclass sortpreserve
    syntax [if] [in] [pweight aweight], OUTcome(varname numeric) MEDiator(varname numeric) ///
        ABSorb(varlist numeric) TREATment(varname) [ CLUSTER(varname) ///
        X(varlist numeric) VERSION(string) BPATH(string) ///
        ADJUST(string) ADJGAP(integer 1) ADJK(integer 3) MINSIGNAL(real 0) ///
        SIGCRIT(string) UNITvar(varname numeric) TIMEvar(varname numeric) ///
        GENest(name) QUIetly COVars(varlist fv) COVARSM(varlist fv) ///
        LEAN ANTicipation(integer 0) KEEPSINGletons ]

    _med2s_mata
    _med2s_parsesig `"`sigcrit'"'
    local sigc = r(c)
    local islean = ("`lean'" != "")
    local ksopt ""
    if ("`keepsingletons'" != "") local ksopt keepsingletons
    if ("`covarsm'" == "") local covarsm "`covars'"

    if (!inlist(lower("`bpath'"), "", "within")) {
        display as error "bpath() was removed: the b-path is always within-unit."
        display as error "  (fi and none were unadjusted comparison specs; see help med2s.)"
        exit 198
    }
    local version = lower("`version'")
    if ("`version'" == "") local version dev
    if (!inlist("`version'", "dev", "levels", "both")) {
        display as error "version() must be dev, levels, or both"
        exit 198
    }
    local adjust = lower("`adjust'")
    if ("`adjust'" == "") local adjust placebo
    if (!inlist("`adjust'", "none", "placebo")) {
        display as error "adjust() must be placebo or none"
        exit 198
    }

    tokenize `absorb'
    if ("`unitvar'" == "") local unitvar `1'
    if ("`timevar'" == "") local timevar `2'
    if ((`anticipation' > 0 | "`adjust'" == "placebo") & "`timevar'" == "") {
        display as error "adjust(placebo) and anticipation() need timevar() (absorb() has no second term)"
        exit 198
    }
    local show = ("`quietly'" == "")

    tempvar touse
    mark `touse' `if' `in'
    markout `touse' `outcome' `mediator' `treatment' `absorb' `unitvar' `x'
    if ("`cluster'" != "") markout `touse' `cluster', strok

    qui count if `touse' & !inlist(`treatment', 0, 1)
    if (r(N) > 0) {
        display as error "treatment `treatment' must be coded 0/1"
        exit 198
    }

    *-> weights (1.1.0): nonnegative, constant within unit; weight-0 units out
    local wt ""
    local wopt ""
    if ("`weight'" != "") {
        tempvar wv
        _med2s_wcheck, touse(`touse') unitvar(`unitvar') wexp(`"`exp'"') gen(`wv') cmd(med2s)
        local wt "[aw=`wv']"
        local wopt "wvar(`wv')"
    }

    *-> anticipation(p): drop untreated rows within p periods before adoption
    *   from everything (both first stages and the estimation sample)
    local R_antic_n = 0
    if (`anticipation' < 0) {
        display as error "anticipation() must be >= 0"
        exit 198
    }
    if (`anticipation' > 0) {
        _med2s_antic, touse(`touse') treatment(`treatment') unitvar(`unitvar') ///
            timevar(`timevar') p(`anticipation')
        local R_antic_n = r(n)
    }

    *-> first stages
    tempvar uY uM est
    med2s_firststage `outcome' if `touse' `wt', absorb(`absorb') treatment(`treatment') ///
        covars(`covars') gen(`uY') quietid `ksopt'
    local R_unid_n = r(nunid)
    local R_sing_n = r(nsingle)
    local R_sing_lost = r(nsingle_tr)
    med2s_firststage `mediator' if `touse' `wt', absorb(`absorb') treatment(`treatment') ///
        covars(`covarsm') gen(`uM') quietid `ksopt'
    local R_unid_n = max(`R_unid_n', r(nunid))
    local R_sing_n = max(`R_sing_n', r(nsingle))
    local R_sing_lost = max(`R_sing_lost', r(nsingle_tr))
    local R_pl_unid_n = .
    local R_pl_sing_n = .
    local R_pl_sing_lost = .
    qui gen byte `est' = `touse' & !missing(`uY') & !missing(`uM')
    qui count if `est'
    local Nest = r(N)

    _med2s_core if `est', usey(`uY') umed(`uM') medlev(`mediator') ///
        treatment(`treatment') unitvar(`unitvar') cluster(`cluster') x(`x') ///
        version(`version') `lean' `wopt'

    local rnames total total_se a a_raw composition b_dev b_dev_se b_lev b_lev_se ///
        dev_nie dev_nde dev_nie_se dev_nde_se lev_nie lev_nde lev_nie_se lev_nde_se ntreat
    foreach s of local rnames {
        local R_`s' = r(`s')
    }
    local R_b_dev_unadj   = `R_b_dev'
    local R_dev_nie_unadj = `R_dev_nie'
    local R_dev_nde_unadj = `R_dev_nde'

    local adjnames b_pl b_pl_se pl_n pl_total pl_a pl_adopt_idx real_adopt_idx ///
        pl_npre real_npre sshare lowsignal mom_c1 mom_v1 mom_c0 mom_v0 ///
        sig_d sig_se sig_t sig_F sig_G
    foreach s of local adjnames {
        local R_`s' = .
    }
    local lo_t = 0
    local lo_s = 0

    *==========================================================================
    * PLACEBO-MOMENT ADJUSTMENT
    *==========================================================================
    if ("`adjust'" == "placebo") {
        tempvar Dp uYp uMp estp plrows trrows tix aix npreR npreP rm1 rm0
        * the gap counts from the start of the anticipation window, so the
        * pseudo-treated rows never overlap the rows anticipation() dropped
        _med2s_pseudotreat if `touse', treatment(`treatment') unitvar(`unitvar') ///
            timevar(`timevar') gap(`=`adjgap'+`anticipation'') k(`adjk') gen(`Dp')
        qui count if `touse' & `treatment'==0 & `Dp'==1
        if (r(N) == 0) {
            display as error "adjust(placebo): no pseudo-treated rows (check adjgap/adjk against pre-periods)"
            exit 2000
        }
        med2s_firststage `outcome' if `touse' & `treatment'==0 `wt', absorb(`absorb') ///
            treatment(`Dp') covars(`covars') gen(`uYp') quietid `ksopt'
        local R_pl_unid_n = r(nunid)
        local R_pl_sing_n = r(nsingle)
        local R_pl_sing_lost = r(nsingle_tr)
        med2s_firststage `mediator' if `touse' & `treatment'==0 `wt', absorb(`absorb') ///
            treatment(`Dp') covars(`covarsm') gen(`uMp') quietid `ksopt'
        local R_pl_unid_n = max(`R_pl_unid_n', r(nunid))
        local R_pl_sing_n = max(`R_pl_sing_n', r(nsingle))
        local R_pl_sing_lost = max(`R_pl_sing_lost', r(nsingle_tr))
        qui gen byte `estp' = `touse' & `treatment'==0 & !missing(`uYp') & !missing(`uMp')
        qui gen byte `plrows' = `estp' & `Dp'==1
        qui gen byte `trrows' = `est' & `treatment'==1

        local leanopt ""
        if (`islean') local leanopt lean nose
        _med2s_pmom if `trrows', uy(`uY') um(`uM') unitvar(`unitvar') ///
            x(`x') `leanopt' genrm(`rm1') `wopt'
        local Tc = r(cov)
        local Tv = r(var)
        local Tdf = r(df)
        _med2s_pmom if `plrows', uy(`uYp') um(`uMp') unitvar(`unitvar') ///
            x(`x') cluster(`cluster') `leanopt' genrm(`rm0') `wopt'
        local Pc = r(cov)
        local Pv = r(var)
        local Pdf = r(df)
        local R_mom_c1 = `Tc'
        local R_mom_v1 = `Tv'
        local R_mom_c0 = `Pc'
        local R_mom_v0 = `Pv'
        local R_b_pl    = r(slope)
        local R_b_pl_se = r(se)
        local b_adj = .
        if (`Tv' < . & `Pv' < . & `Tv' > 0) {
            local R_sshare = 1 - `Pv'/`Tv'
            if (`Tv' > `Pv') local b_adj = (`Tc' - `Pc')/(`Tv' - `Pv')
        }

        *-> placebo readouts: size, pre-trends, composition (lean: size only)
        qui count if `plrows'
        local R_pl_n = r(N)
        if (!`islean') {
            qui summarize `uYp' if `plrows' `wt'
            local R_pl_total = r(mean)
            qui summarize `uMp' if `plrows' `wt'
            local plm1 = r(mean)
            qui summarize `uMp' if `estp' & `Dp'==0 `wt'
            local R_pl_a = `plm1' - r(mean)
            qui egen long `tix' = group(`timevar') if `touse'
            qui by `unitvar', sort: egen long `aix' = min(cond(`touse' & `treatment'==1, `tix', .))
            qui by `unitvar': egen long `npreR' = total(`est' & `treatment'==0)
            qui by `unitvar': egen long `npreP' = total(`estp' & `Dp'==0)
            qui summarize `aix' if `trrows' `wt'
            local R_real_adopt_idx = r(mean)
            qui summarize `aix' if `plrows' `wt'
            local R_pl_adopt_idx = r(mean)
            qui summarize `npreR' if `trrows' `wt'
            local R_real_npre = r(mean)
            qui summarize `npreP' if `plrows' `wt'
            local R_pl_npre = r(mean)
        }

        *-> signal test: is d = v1 - v0 distinguishable from zero?
        if (`R_mom_v1' < . & `R_mom_v0' < .) {
            local R_sig_d = `R_mom_v1' - `R_mom_v0'
            local clv "`cluster'"
            if ("`clv'" == "") local clv `unitvar'
            _med2s_sigse, r1(`rm1') r0(`rm0') rows1(`trrows') rows0(`plrows') ///
                df1(`Tdf') df0(`Pdf') clvar(`clv') `wopt'
            local R_sig_se = r(se)
            local R_sig_G  = r(G)
            if (`R_sig_se' < . & `R_sig_se' > 0) {
                local R_sig_t = `R_sig_d'/`R_sig_se'
                local R_sig_F = (`R_sig_t')^2
            }
        }
        if (`sigc' < .) local lo_t = (`R_sig_t' >= . | `R_sig_t' < `sigc')
        local lo_s = (`minsignal' > 0 & `R_sshare' < `minsignal')
        local R_lowsignal = (`lo_t' | `lo_s' | `R_sshare' >= .)

        *-> headline b-path, NIE, NDE become the adjusted values
        local R_b_dev    = `b_adj'
        local R_b_dev_se = .
        local R_dev_nie  = `R_a' * `R_b_dev'
        local R_dev_nde  = `R_total' - `R_dev_nie'
        local R_dev_nie_se = .
        local R_dev_nde_se = .
    }

    if ("`genest'" != "") {
        capture drop `genest'
        qui gen byte `genest' = `est'
    }

    *==========================================================================
    * DISPLAY
    *==========================================================================
    if (`show') {
        local vlev = inlist("`version'", "levels", "both")
        display as txt _n "{hline 76}"
        display as txt "med2s 1.1.0: did2s-based mediation, staggered adoption"
        display as txt "  outcome `outcome'   mediator `mediator'   treatment `treatment'   absorb(`absorb')"
        if ("`adjust'" == "placebo") display as txt "  b-path: within, placebo-adjusted (gap `adjgap', k `adjk')" _c
        else display as txt "  b-path: within, UNADJUSTED" _c
        display as txt "   N = " as res `Nest' as txt ", treated rows " as res `R_ntreat'
        if ("`weight'" != "") display as txt "  weights: [`weight' `exp'], constant within `unitvar'"
        if (`anticipation' > 0) display as txt "  anticipation(`anticipation'): " as res `R_antic_n' ///
            as txt " untreated row(s) before adoption excluded; placebo gap counted from that window"
        if (`R_sing_n' > 0) {
            display as txt "  singletons: " as res `R_sing_n' as txt " untreated row(s) dropped; " ///
                as res `R_sing_lost' as txt " treated row(s) lost their counterfactual"
        }
        if (`R_pl_sing_n' < . & `R_pl_sing_n' > 0) {
            display as txt "  singletons in the placebo refit: " as res `R_pl_sing_n' as txt ///
                " row(s) dropped; " as res `R_pl_sing_lost' as txt " placebo row(s) lost"
        }
        if (`R_sing_n' > 0 | (`R_pl_sing_n' < . & `R_pl_sing_n' > 0)) {
            display as txt "    (singleton fixed effects are dropped, as in reghdfe; keepsingletons keeps them)"
        }
        if (`R_unid_n' > 0 | (`R_pl_unid_n' < . & `R_pl_unid_n' > 0)) {
            display as txt "  identification: " as res `R_unid_n' as txt " treated row(s)" _c
            if (`R_pl_unid_n' < .) display as txt " and " as res `R_pl_unid_n' as txt " placebo row(s)" _c
            display as txt " dropped: counterfactual not"
            display as txt "    identified (fixed effects in different connected components of the"
            display as txt "    untreated rows); see {help med2s##identification:help med2s}."
        }
        display as txt "{hline 76}"
        display as txt %-34s "effect" %11s "estimate" %11s "se(naive)"
        display as txt %-34s "Total" as res %11.4f `R_total' %11.4f `R_total_se'
        display as txt %-34s "NIE (indirect)" as res %11.4f `R_dev_nie' %11.4f `R_dev_nie_se'
        display as txt %-34s "NDE (direct)" as res %11.4f `R_dev_nde' %11.4f `R_dev_nde_se'
        if (`vlev') {
            display as txt %-34s "levels NIE (comparison, unadj.)" as res %11.4f `R_lev_nie' %11.4f `R_lev_nie_se'
            display as txt %-34s "levels NDE (comparison, unadj.)" as res %11.4f `R_lev_nde' %11.4f `R_lev_nde_se'
        }
        display as txt _n "  paths"
        display as txt "    a (deviation)               " as res %10.4f `R_a'
        display as txt "    a_raw (levels contrast)     " as res %10.4f `R_a_raw' ///
            as txt "  = a + composition " as res %9.4f `R_composition'
        if ("`adjust'" == "placebo") {
            display as txt "    b (within, adjusted)        " as res %10.4f `R_b_dev'
            display as txt "    b (within, unadjusted)      " as res %10.4f `R_b_dev_unadj' ///
                as txt "  -> NIE " as res %9.4f `R_dev_nie_unadj'
        }
        else display as txt "    b (within, unadjusted)      " as res %10.4f `R_b_dev'
        if (`vlev') display as txt "    b (levels, comparison)      " as res %10.4f `R_b_lev'

        if ("`adjust'" == "placebo") {
            display as txt _n "  placebo rows: " as res `R_pl_n' as txt ///
                "   placebo slope " as res %8.4f `R_b_pl' as txt ///
                "   signal share 1-v0/v1 " as res %6.3f `R_sshare'
            if (!`islean') {
                display as txt "    composition: adoption index " as res %5.2f `R_pl_adopt_idx' ///
                    as txt " (treated " as res %5.2f `R_real_adopt_idx' as txt "), pre-periods " ///
                    as res %4.1f `R_pl_npre' as txt " (treated " as res %4.1f `R_real_npre' as txt ")"
                display as txt "    pre-period residuals: Y " as res %8.4f `R_pl_total' ///
                    as txt "   M " as res %8.4f `R_pl_a' ///
                    as txt "   (tested at gap 0 by med2s_diag, tests(anticipation))"
            }
            display as txt "    signal test d = v1-v0 " as res %9.4f `R_sig_d' as txt "  se " ///
                as res %9.4f `R_sig_se' as txt "  t_d " as res %6.2f `R_sig_t' ///
                as txt "  (" as res `R_sig_G' as txt " clusters)"
            if (`R_lowsignal') {
                local why ""
                if (`lo_t') local why "t_d below `sigc'"
                if (`lo_s') {
                    if ("`why'" != "") local why "`why'; "
                    local why "`why'signal share below `minsignal'"
                }
                if (`R_sshare' >= .) {
                    if ("`why'" != "") local why "`why'; "
                    local why "`why'moments undefined"
                }
                display as error "    LOW SIGNAL (`why'): treatment-induced mediator variance is not"
                display as error "    distinguishable from zero, so the adjusted b-path may not be identified."
                display as error "    This is a label; report the med2s_ci percentile interval unconditionally."
            }
            if (`R_sig_G' < 100 & `sigc' < .) {
                display as txt "    fewer than 100 clusters: the analytic t_d flag is liberal here"
                display as txt "    (false pass ~10% at 34 clusters); read med2s_ci's bootstrap bound for d."
            }
            display as txt "    naive SEs are not defined for adjusted quantities: use med2s_ci."
        }
        else {
            display as error _n "  UNADJUSTED: this b-path mixes the treatment-induced mediator shift with"
            display as error "  the mediator's ordinary variation and is biased toward it (22-25% median"
            display as error "  bias in the simulations). Use only where adjust(placebo) cannot run."
        }
        display as txt "{hline 76}"
    }

    foreach s of local rnames {
        return scalar `s' = `R_`s''
    }
    foreach s of local adjnames {
        return scalar `s' = `R_`s''
    }
    return scalar b_dev_unadj   = `R_b_dev_unadj'
    return scalar dev_nie_unadj = `R_dev_nie_unadj'
    return scalar dev_nde_unadj = `R_dev_nde_unadj'
    return scalar unid_n        = `R_unid_n'
    return scalar pl_unid_n     = `R_pl_unid_n'
    return scalar sing_n        = `R_sing_n'
    return scalar sing_lost     = `R_sing_lost'
    return scalar pl_sing_n     = `R_pl_sing_n'
    return scalar pl_sing_lost  = `R_pl_sing_lost'
    return scalar N             = `Nest'
    return scalar anticipation  = `anticipation'
    return scalar antic_n       = `R_antic_n'
    return scalar sigcrit       = `sigc'
    return scalar minsignal     = `minsignal'
    return scalar adjgap        = `adjgap'
    return scalar adjk          = `adjk'
    return local wtype   "`weight'"
    return local wexp    `"`exp'"'
    return local adjust  "`adjust'"
    return local version "`version'"
    return local cmd     "med2s"
end
