*! med2s_diag 1.1.0  2026-12-14  med2s package
*
* 1.1.0  Weights: [pweight|aweight], with med2s's rules (_med2s_wcheck:
*      nonnegative, constant within unit, weight-0 units out).
*      - anticipation: did2s with weights (weighted first stage; ATT = weighted
*        mean residual; corrected SE with the weights), _med2s_att.
*      - placebo grid: med2s with the weights.
*      - unit-trend test: residuals from the weighted first stage; the F / t
*        statistic still counts each unit once (it tests whether units have
*        their own trends; its size was validated unweighted). The trend
*        slope (beta) and correlation are weighted by the unit weights.
*      - joint-growth test: profiles are weighted means per event time, the
*        event-study SE is the weighted corrected one (_med2s_growthes), b's
*        influence is weighted (_med2s_bpsi); the slope over event times
*        still weights event times equally.
*      - clusters: G counts clusters; effective G is 1/HHI of weight shares.
*      Unweighted output is unchanged.
* 1.0.0  First public release. Every first stage applies the singleton and
*      identification screens of med2s_firststage (including the
*      anticipation check's placebo first stage, _med2s_patt);
*      keepsingletons keeps singletons. The joint-growth test tags each event
*      time on its first kept row (dev 4.x used the first row in sort order,
*      so an event time whose first row had been screened out was dropped).
*      2026-12-01: the trend tests are named for what they test. Returns
*      d1_* became trend_* (the unit-trend test) and d4_* became growth_*
*      (the joint-growth test; d4_a_growth/d4_nde_growth became
*      growth_a_rate/growth_nde_rate). Otherwise = dev 4.3.
* dev 4.3  The NDE-slope SE carries b's sampling error (delta method). 4.2 treated
*      b as fixed; M8d measured that SE's size at .055 where the mediator
*      shift grows .10 per period and .075 at .20, because the omitted term
*      is Var(b) x a-slope^2. NDE-slope = s_Y - b s_A, so its cluster score
*      is the fixed-b score minus s_A times b's cluster score. b's score
*      (_med2s_bpsi) is the influence of each treated and placebo moment
*      row on b = (c1 - c0)/(v1 - v0), from the same partialled residuals
*      med2s uses; like the signal test's se(d) it treats the first-stage
*      residuals as data. New returns: growth_nde_se_fixed (the 4.2 SE),
*      growth_b_se, growth_nde_bcov, growth_bdiff (b rebuilt here vs med2s's b, a
*      check, ~1e-15). growth_nde_se, _z, _p and growth_flag now use the full SE.
* dev 4.2  The joint-growth test becomes a test. Each of its slopes (a-path profile, residual direct-
*      effect profile) gets the did2s first-stage-corrected cluster SE: the
*      profiles are an event study of the first-stage residuals (one dummy per
*      kept event time), and each slope is the contrast w'beta over event
*      times, so var = w'Vw (med2s.mata 4.2, _med2s_growthes). Two-sided p per
*      slope; the JOINT GROWTH flag fires when both p < 0.05 (an intersection-
*      union test: no multiplicity correction). growth_dir = sign(a-slope x
*      NDE-slope) is the predicted direction of the b-path bias. The NDE slope
*      treats b as fixed (its sampling error is omitted: second order unless
*      the a-slope is large; measured in M8 cell b1). Point values of every
*      joint-growth return are unchanged from 4.1.1. New returns: growth_a_se growth_a_z growth_a_p
*      growth_nde_se growth_nde_z growth_nde_p growth_flag growth_dir growth_G growth_esdiff.
*      M8b (empirical thresholds) motivated it: a joint rule separates the
*      harmful joint growth (b +6.5% at shift .10 / direct .15 per period)
*      from growth in either alone.
* dev 4.1.1  string cluster ids: cluster() is marked out with strok (4.1 marked
*      out every row, and the first Mata call failed with r(3301)).
* dev 4.1  The unit-trend test is cluster-aware. When clusters contain more than one unit, the
*      F(q, n_u - 2q) reference assumes the q unit trend slopes are
*      independent, which shared cluster x time shocks break: m7c measured
*      unit-trend false alarms of .125 (G = 50) and .148 (G = 210) under clustered
*      assignment, with mean F still 1.0 (too wide, not shifted). The test is
*      now a cluster-robust t: z_i = ESS_i / s^2 - 1 per unit (mean 0 and,
*      under iid errors, variance 2 under H0), summed within clusters, t =
*      sum(z) / sqrt(G/(G-1) sum_g (C_g - Cbar)^2), one-sided, t(G-1).
*      With one unit per cluster (cluster = unit, as in every unclustered
*      design) the validated F test is used unchanged (m7c: size .035-.063).
*      Returns trend_ref (0 = F, 1 = cluster t), trend_G, trend_m_t, trend_y_t.
*      Text: anticipation is settled before the unit-trend test is read
*      (m7c: anticipation alone trips it 12-17%); the joint-growth reading (m7b).
* Diagnostics for med2s. Cheap: no bootstrap anywhere; about 10 first-stage
* fits with the default grid (plus two for the joint-growth SEs).
*
*   tests(all) = anticipation placebo trend clusters   (default)
*
*   anticipation  pre-period ATTs of Y (pl_total) and M (pl_a) at gap 0, i.e.
*                 the antk() periods just before adoption (just before the
*                 anticipation(p) window if p > 0), each with the did2s
*                 first-stage-corrected cluster SE. They have complementary
*                 power (M3a): pl_total catches anticipation in Y (~99%),
*                 pl_a is the only signal when only M anticipates (<45%).
*                 Flag: either p < 0.025 (Bonferroni, 5% overall).
*                 Low power against M-only anticipation is why the help file
*                 recommends a generous anticipation(p), not a search.
*   placebo       grid over gap() x k(): placebo slope, signal share, t_d and
*                 the adjusted b per window. Robustness only: the adjusted b
*                 should be stable across windows. (b drifting with gap is NOT
*                 an anticipation test; M3 withdrew that reading.)
*   trend         Unit-trend test: unit-specific linear trends in the untreated-
*                 row first-stage residuals of M (gate) and Y (F, or a
*                 cluster-robust t when clusters hold several units), plus the
*                 correlation and regression slope (beta) of the unit trend
*                 slopes. M4: trends attenuate the adjusted b-path while the
*                 signal flag stays silent; the unit-trend F detects them.
*                 Joint-growth test: event-time slopes of the a-path profile and of the
*                 residual direct-effect profile, each with a corrected SE
*                 (4.2), and the joint-growth flag.
*   clusters      G, treated clusters, units, rows-based effective number of
*                 clusters 1/HHI, with the M2 and M6 guidance.
*
* REFERENCE DISTRIBUTIONS (new in 4.0 -- the simulations thresholded these
* diagnostics against clean-cell percentiles, which do not transfer to user
* data): the unit-trend test uses F(q, n_untreated - 2q), q = units with an estimable slope,
* or the 4.1 cluster-robust t(G-1); the anticipation check and the joint-growth test use
* normal p-values of b/se. Size checked in M7 (m7c): unclustered .033-.068 for
* every reference; clustered, unit-trend t .024-.037 (G 20-210; the F was .125-.148),
* anticipation check .105 at G 50 skewed, .060-.072 at G 50 equal, G 20
* equal and G 210 skewed. Joint-growth size and power: M8 (m8d).
*
* Replaces med2s_diag.do r3.2 and med2s_trenddiag.do r3.2. Removed: gate
* (rho_M), ratio, cohort, permwin, negctrl (+ leak-localizer, med2s_split),
* and the other simulation-era trend diagnostics (incl. early/late b).
*------------------------------------------------------------------------------
program define med2s_diag, rclass
    syntax [if] [in] [pweight aweight], OUTcome(varname numeric) MEDiator(varname numeric) ///
        ABSorb(varlist numeric) TREATment(varname) CLUSTER(varname) ///
        [TESTS(string) UNITvar(varname numeric) TIMEvar(varname numeric) ///
         X(varlist numeric) COVars(varlist fv) COVARSM(varlist fv) ///
         ANTicipation(integer 0) ADJGAP(integer 1) ADJK(integer 3) ///
         GAP(numlist integer >=0) K(numlist integer >0) ANTK(integer 2) ///
         MINSUPP(real 0.5) SIGCRIT(string) KEEPSINGletons]

    _med2s_mata
    if ("`covarsm'" == "") local covarsm "`covars'"
    tokenize `absorb'
    if ("`unitvar'" == "") local unitvar `1'
    if ("`timevar'" == "") local timevar `2'
    if ("`timevar'" == "") {
        display as error "med2s_diag needs timevar() (absorb() has no second term)"
        exit 198
    }
    local tests = lower(strtrim("`tests'"))
    if ("`tests'" == "" | "`tests'" == "all") local tests anticipation placebo trend clusters
    foreach t of local tests {
        if (!inlist("`t'", "anticipation", "placebo", "trend", "clusters")) {
            display as error "tests(): unknown test `t' (anticipation placebo trend clusters, or all)"
            display as error "  gate, ratio, cohort, permwin and negctrl were removed before the 1.0.0 release."
            exit 198
        }
    }
    if ("`gap'" == "") local gap 0 1 2 3
    if ("`k'" == "")   local k 3

    *-> numeric cluster id (the corrected SE and the counts need one)
    local clnum `cluster'
    capture confirm numeric variable `cluster'
    if (_rc) {
        tempvar clid
        qui egen long `clid' = group(`cluster')
        local clnum `clid'
    }

    *-> sample: touse0 before anticipation(), touse after (as inside med2s)
    tempvar touse0 touse
    mark `touse0' `if' `in'
    markout `touse0' `outcome' `mediator' `treatment' `absorb' `unitvar' `timevar' `x'
    markout `touse0' `cluster', strok
    qui count if `touse0' & !inlist(`treatment', 0, 1)
    if (r(N) > 0) {
        display as error "treatment `treatment' must be coded 0/1"
        exit 198
    }
    local wt ""
    local wopt ""
    if ("`weight'" != "") {
        tempvar wv
        _med2s_wcheck, touse(`touse0') unitvar(`unitvar') wexp(`"`exp'"') gen(`wv') cmd(med2s_diag)
        local wt "[aw=`wv']"
        local wopt "wvar(`wv')"
    }
    qui gen byte `touse' = `touse0'
    local antic_n = 0
    if (`anticipation' > 0) {
        _med2s_antic, touse(`touse') treatment(`treatment') unitvar(`unitvar') ///
            timevar(`timevar') p(`anticipation')
        local antic_n = r(n)
    }
    local mopts outcome(`outcome') mediator(`mediator') absorb(`absorb') ///
        treatment(`treatment') cluster(`cluster') unitvar(`unitvar') timevar(`timevar') ///
        x(`x') covars(`covars') covarsm(`covarsm') anticipation(`anticipation') ///
        sigcrit(`sigcrit') `keepsingletons'

    display as txt _n "{hline 78}"
    display as txt "med2s_diag 1.1.0 -- tests: `tests'"
    display as txt "  outcome `outcome'   mediator `mediator'   cluster `cluster'" ///
        cond(`anticipation' > 0, "   anticipation(`anticipation'): `antic_n' rows excluded", "")
    if ("`weight'" != "") display as txt "  weights: [`weight' `exp'], constant within `unitvar'"
    display as txt "{hline 78}"

    local want_ant : list posof "anticipation" in tests
    local want_pl  : list posof "placebo" in tests
    local want_tr  : list posof "trend" in tests
    local want_cl  : list posof "clusters" in tests

    *==========================================================================
    * ANTICIPATION: pre-period ATTs at gap 0
    *==========================================================================
    if (`want_ant') {
        tempvar Dp
        _med2s_pseudotreat if `touse', treatment(`treatment') unitvar(`unitvar') ///
            timevar(`timevar') gap(`anticipation') k(`antk') gen(`Dp')
        qui count if `touse' & `treatment'==0 & `Dp'==1
        local ant_n = r(N)
        if (`ant_n' == 0) {
            display as error "anticipation check: no pre-adoption rows at gap 0, k `antk'"
            exit 2000
        }
        foreach v in total a {
            if ("`v'" == "total") local var `outcome'
            else                  local var `mediator'
            local cvo covars(`covars')
            if ("`v'" == "a") local cvo covars(`covarsm')
            _med2s_patt `var' if `touse' & `treatment'==0, absorb(`absorb') ///
                treatment(`Dp') cluster(`clnum') `cvo' `keepsingletons' `wopt'
            local ant_`v'    = r(b)
            local ant_`v'_se = r(se)
            local ant_`v'_z  = r(b)/r(se)
            local ant_`v'_p  = 2*normal(-abs(`ant_`v'_z'))
        }
        local ant_flag = (`ant_total_p' < 0.025 | `ant_a_p' < 0.025)

        display as txt _n "ANTICIPATION: pre-adoption ATTs, the `antk' period(s) just before " ///
            cond(`anticipation' > 0, "the anticipation window", "adoption") " (" as res `ant_n' as txt " rows)"
        display as txt %-24s "" %11s "ATT" %11s "se" %9s "z" %9s "p"
        display as txt %-24s "  Y  (pl_total)" as res %11.4f `ant_total' %11.4f `ant_total_se' ///
            %9.2f `ant_total_z' %9.4f `ant_total_p'
        display as txt %-24s "  M  (pl_a)" as res %11.4f `ant_a' %11.4f `ant_a_se' ///
            %9.2f `ant_a_z' %9.4f `ant_a_p'
        if (`ant_flag') {
            display as error "  -> ANTICIPATION: a pre-adoption shift (either p < 0.025). Raise anticipation()."
            display as error "     Anticipation left in the untreated rows biases the a-path ~10% per period."
        }
        else {
            display as txt "  -> no pre-adoption shift detected. Power is low when only M anticipates"
            display as txt "     (<45% in M3a): this does not license anticipation(0). Set p generously."
        }
        display as txt "  se: did2s first-stage-corrected, clustered on `cluster'. Flag: either p < 0.025."
        foreach v in total a {
            return scalar ant_`v'    = `ant_`v''
            return scalar ant_`v'_se = `ant_`v'_se'
            return scalar ant_`v'_z  = `ant_`v'_z'
            return scalar ant_`v'_p  = `ant_`v'_p'
        }
        return scalar ant_flag = `ant_flag'
        return scalar ant_n    = `ant_n'
        return scalar ant_k    = `antk'
    }

    *==========================================================================
    * PLACEBO GRID
    *==========================================================================
    if (`want_pl') {
        tempname P
        local nok = 0
        foreach g of local gap {
            foreach kk of local k {
                capture med2s if `touse0' `wt', `mopts' adjust(placebo) adjgap(`g') adjk(`kk') quietly
                if (_rc) {
                    matrix `P' = nullmat(`P') \ (`g', `kk', 0, ., ., ., ., ., ., ., .)
                    continue
                }
                local ++nok
                if (`nok' == 1) {
                    local real_aix  = r(real_adopt_idx)
                    local real_npre = r(real_npre)
                    local real_b    = r(b_dev_unadj)
                }
                matrix `P' = nullmat(`P') \ (`g', `kk', r(pl_n), r(b_pl), r(b_pl_se), ///
                    r(sshare), r(sig_t), r(b_dev), r(dev_nie), r(pl_adopt_idx), r(pl_npre))
            }
        }
        matrix colnames `P' = gap k N b_pl b_pl_se signal t_d b_adj nie adopt_idx npre
        if (`nok' == 0) {
            display as error "placebo grid: every (gap, k) window failed"
            exit 2000
        }
        display as txt _n "PLACEBO GRID (robustness: b_adj should be stable across windows)"
        display as txt %4s "gap" %4s "k" %7s "N" %9s "b_pl" %8s "se" %8s "signal" %7s "t_d" ///
            %9s "b_adj" %9s "NIE" %10s "adopt_idx" %6s "npre"
        display as txt %8s "treated" %7s "" as res %9.4f `real_b' as txt %8s "" %8s "" %7s "" ///
            %9s "" %9s "" as res %10.2f `real_aix' %6.1f `real_npre' as txt "   (b_pl col: unadjusted b)"
        local nr = rowsof(`P')
        forvalues i = 1/`nr' {
            display as res %4.0f `P'[`i',1] %4.0f `P'[`i',2] %7.0f `P'[`i',3] %9.4f `P'[`i',4] ///
                %8.4f `P'[`i',5] %8.3f `P'[`i',6] %7.2f `P'[`i',7] %9.4f `P'[`i',8] ///
                %9.4f `P'[`i',9] %10.2f `P'[`i',10] %6.1f `P'[`i',11]
        }
        display as txt "  b_pl ~ 0: ordinary mediator variation does not move Y (the adjustment"
        display as txt "  disattenuates); b_pl ~ treated b: it does (little adjustment). gap counts from"
        display as txt "  the start of the anticipation window. Headline window: gap `adjgap', k `adjk'."
        return matrix placebo = `P'
    }

    *==========================================================================
    * TREND: the unit-trend test (gate) and the joint-growth test
    *==========================================================================
    if (`want_tr') {
        tempvar uY uM est trrows urows ket
        med2s_firststage `outcome' if `touse' `wt', absorb(`absorb') treatment(`treatment') ///
            covars(`covars') gen(`uY') quietid `keepsingletons'
        med2s_firststage `mediator' if `touse' `wt', absorb(`absorb') treatment(`treatment') ///
            covars(`covarsm') gen(`uM') quietid `keepsingletons'
        qui gen byte `est'    = `touse' & !missing(`uY') & !missing(`uM')
        qui gen byte `trrows' = `est' & `treatment' == 1
        qui gen byte `urows'  = `est' & `treatment' == 0

        _med2s_trend if `urows', uy(`uY') um(`uM') unitvar(`unitvar') timevar(`timevar') ///
            cluster(`clnum') `wopt'
        foreach s in trend_m_share trend_y_share trend_m_f trend_y_f trend_m_p trend_y_p trend_m_q trend_m_dfr ///
            trend_corr trend_slope trend_nunits trend_ref trend_G trend_m_t trend_y_t {
            local `s' = r(`s')
        }
        local trend_flag = (`trend_m_p' < 0.05)

        * headline adjusted b for the joint-growth test (the estimator's own value)
        quietly med2s if `touse0' `wt', `mopts' adjust(placebo) adjgap(`adjgap') adjk(`adjk') quietly
        local b_adj = r(b_dev)
        _med2s_growth, uy(`uY') um(`uM') trrows(`trrows') urows(`urows') touse(`touse') ///
            treatment(`treatment') unitvar(`unitvar') timevar(`timevar') ///
            badj(`b_adj') minsupp(`minsupp') genet(`ket') `wopt'
        foreach s in growth_ne growth_a_slope growth_nde_slope growth_a_rate growth_nde_rate growth_a_mean growth_nde_mean {
            local `s' = r(`s')
        }

        *-> 4.2/4.3: corrected SEs of the two slopes, and the joint flag
        foreach s in growth_a_se growth_a_z growth_a_p growth_nde_se growth_nde_z growth_nde_p growth_flag growth_dir growth_G growth_esdiff ///
            growth_nde_se_fixed growth_b_se growth_nde_bcov growth_bdiff {
            local `s' = .
        }
        if (`growth_ne' >= 3 & `growth_ne' < . & `b_adj' < .) {
            tempvar psib
            _med2s_bpsi, outcome(`outcome') mediator(`mediator') absorb(`absorb') ///
                treatment(`treatment') unitvar(`unitvar') timevar(`timevar') touse(`touse') ///
                uy(`uY') um(`uM') x(`x') covars(`covars') covarsm(`covarsm') ///
                anticipation(`anticipation') adjgap(`adjgap') adjk(`adjk') gen(`psib') `keepsingletons' `wopt'
            local b_rep = r(b)
            local growth_bdiff = reldif(`b_rep', `b_adj')
            _med2s_growthse, yvar(`outcome') mvar(`mediator') est(`est') treatment(`treatment') ///
                absorb(`absorb') cluster(`clnum') et(`ket') badj(`b_adj') ///
                covars(`covars') covarsm(`covarsm') psib(`psib') `wopt'
            local es_a  = r(a_slope)
            local es_n  = r(nde_slope)
            local growth_a_se   = r(a_se)
            local growth_nde_se = r(nde_se)
            local growth_nde_se_fixed = r(nde_se_fixed)
            local growth_b_se     = r(b_se)
            local growth_nde_bcov = r(nde_bcov)
            local growth_G      = r(G)
            if (`growth_a_se' < . & `growth_a_se' > 0 & `growth_nde_se' < . & `growth_nde_se' > 0) {
                local growth_a_z   = `es_a'/`growth_a_se'
                local growth_nde_z = `es_n'/`growth_nde_se'
                local growth_a_p   = 2*normal(-abs(`growth_a_z'))
                local growth_nde_p = 2*normal(-abs(`growth_nde_z'))
                local growth_flag  = (`growth_a_p' < 0.05 & `growth_nde_p' < 0.05)
                local growth_dir   = sign(`es_a' * `es_n')
            }
            * the event-study slopes must reproduce the profile slopes (a check, returned)
            local growth_esdiff = max(reldif(`es_a', `growth_a_slope'), reldif(`es_n', `growth_nde_slope'))
        }

        display as txt _n "UNIT TRENDS: unit-specific linear trends in untreated-row first-stage residuals"
        display as txt %-24s "" %9s "F" %9s "t" %10s "p" %10s "share"
        display as txt %-24s "  M (gate)" as res %9.3f `trend_m_f' %9.2f `trend_m_t' %10.4f `trend_m_p' %10.3f `trend_m_share'
        display as txt %-24s "  Y" as res %9.3f `trend_y_f' %9.2f `trend_y_t' %10.4f `trend_y_p' %10.3f `trend_y_share'
        display as txt "  unit trend slopes, Y on M: slope (beta) " as res %8.4f `trend_slope' ///
            as txt "   corr " as res %6.3f `trend_corr' as txt "   (" as res `trend_nunits' as txt " units)"
        if (`trend_flag') {
            display as error "  -> UNIT TRENDS IN M (p < 0.05). They inflate treated-row mediator variance and"
            display as error "     attenuate the adjusted b-path toward beta, with the signal flag silent"
            display as error "     (M4: b_hat = (b + beta*x)/(1 + x), x rising with F - 1). Report as a"
            display as error "     limitation; the calibration constant is DGP-specific, so no correction is"
            display as error "     applied here."
        }
        else display as txt "  -> no unit trends detected in M."
        if (`trend_ref' == 1) display as txt "  reference: cluster-robust t(" as res `trend_G' - 1 ///
            as txt "), " as res `trend_G' as txt " clusters of units (unit trends share cluster shocks)"
        else display as txt "  reference: F(" as res `trend_m_q' as txt ", " as res `trend_m_dfr' ///
            as txt "); share is not comparable across panel lengths, F is."
        display as txt "  Read this test after anticipation() is settled: unmodelled anticipation"
        display as txt "  alone looks like a unit trend (the test fired 12-17% under anticipation in M7)."

        display as txt _n "JOINT GROWTH: event-time slopes over " as res `growth_ne' as txt " event times" ///
            "   (se: did2s-corrected, clustered on `cluster')"
        display as txt %-24s "" %11s "slope" %10s "se" %9s "p" %11s "growth/pd"
        display as txt %-24s "  a-path profile" as res %11.4f `growth_a_slope' %10.4f `growth_a_se' ///
            %9.4f `growth_a_p' %11.3f `growth_a_rate'
        display as txt %-24s "  direct-effect profile" as res %11.4f `growth_nde_slope' %10.4f `growth_nde_se' ///
            %9.4f `growth_nde_p' %11.3f `growth_nde_rate'
        if (`growth_flag' == 1) {
            display as error "  -> JOINT GROWTH (both slopes p < 0.05). The mediator shift and the direct"
            display as error "     effect both change with event time; the within b-path absorbs part of the"
            display as error "     direct effect's drift. Predicted direction of the b-path bias: " ///
                cond(`growth_dir' > 0, "UPWARD", "DOWNWARD") "."
            display as error "     Report as a limitation; the flag detects the condition, not its size."
        }
        else if (`growth_flag' == 0) {
            display as txt "  -> no joint growth detected. One profile growing alone did not bias b (M4, M7)."
        }
        else display as txt "  -> joint-growth test not computed (fewer than 3 event times, or b undefined)."
        display as txt "  Flag: both slopes p < 0.05, two-sided (intersection-union). The direct-effect"
        display as txt "  slope's se includes the sampling error of b (delta method)."

        foreach s in trend_m_share trend_y_share trend_m_f trend_y_f trend_m_p trend_y_p trend_corr trend_slope trend_nunits ///
            trend_ref trend_G trend_m_t trend_y_t trend_flag growth_ne growth_a_slope growth_nde_slope growth_a_rate growth_nde_rate ///
            growth_a_mean growth_nde_mean growth_a_se growth_a_z growth_a_p growth_nde_se growth_nde_z growth_nde_p growth_flag growth_dir ///
            growth_G growth_esdiff growth_nde_se_fixed growth_b_se growth_nde_bcov growth_bdiff {
            return scalar `s' = ``s''
        }
    }

    *==========================================================================
    * CLUSTERS
    *==========================================================================
    if (`want_cl') {
        _med2s_clusters if `touse', cluster(`clnum') unitvar(`unitvar') treatment(`treatment') `wopt'
        foreach s in G G_treated units G_eff hhi nested {
            local cl_`s' = r(`s')
        }
        display as txt _n "CLUSTERS (`cluster')"
        display as txt "  clusters G " as res `cl_G' as txt "   with treated rows " as res `cl_G_treated' ///
            as txt "   units " as res `cl_units' as txt "   effective G (1/HHI of " ///
            cond("`weight'" != "", "weight", "row") " shares) " ///
            as res %7.1f `cl_G_eff'
        if (!`cl_nested') display as error "  -> units are not nested in clusters: some unit appears in more than one cluster."
        display as txt "  Cluster at the level treatment is assigned: resampling below it gave NIE"
        display as txt "  coverage .29-.93 in M2. At the right level coverage was nominal from"
        display as txt "  G = 20 with equal-sized clusters, and 1-2 points light below G ~ 200 when"
        display as txt "  sizes are skewed (effective G well below G). The signal flag's analytic t_d"
        display as txt "  is calibrated from ~700 clusters (M6); below ~100 read med2s_ci's bootstrap bound."
        foreach s in G G_treated units G_eff hhi nested {
            return scalar cl_`s' = `cl_`s''
        }
    }
    display as txt "{hline 78}"
    return scalar anticipation = `anticipation'
    return scalar antic_n = `antic_n'
    return local tests "`tests'"
    return local wtype "`weight'"
    return local wexp  `"`exp'"'
end


*==============================================================================
* Placebo ATT with the did2s first-stage-corrected cluster SE.
*   First stage of `varlist' on the rows in `if' with treatment(`treatment')
*   (the pseudo-treatment); ATT = mean residual over its treated rows.
*==============================================================================
program define _med2s_patt, rclass
    syntax varname(numeric) [if], ABSorb(varlist numeric) TREATment(varname) ///
        CLUSTER(varname numeric) [COVars(varlist fv) TOLerance(real 1e-12) MAXITer(integer 2000) ///
        KEEPSINGletons WVAR(varname numeric)]
    marksample touse
    markout `touse' `treatment' `absorb' `cluster' `wvar'
    if ("`covars'" != "") {
        fvrevar `covars', list
        markout `touse' `r(varlist)'
    }
    qui count if `touse'
    if (r(N) == 0) {
        display as error "anticipation check: no observations"
        exit 2000
    }
    tempvar noid adj
    qui gen byte `noid' = 0
    local iter = 0
    local more = 1
    while (`more' == 1 & `iter' < 20) {
        local ++iter
        mata: st_numscalar("__med2s_nid", _med2s_flag_nosupp("`absorb'", "`treatment'", "`touse'", "", "`noid'"))
        if (scalar(__med2s_nid) > 0) qui replace `touse' = 0 if `noid'
        else local more = 0
    }
    capture scalar drop __med2s_nid
    local Qvars ""
    if ("`covars'" != "") {
        fvrevar `covars' if `touse'
        local Qvars "`r(varlist)'"
    }
    * 1.0.0: singleton screen, as in med2s_firststage
    if ("`keepsingletons'" == "") {
        tempvar sing
        qui gen byte `sing' = 0
        mata: st_numscalar("__med2s_ns", _med2s_peel_single("`absorb'", "`treatment'", "`touse'", "`sing'"))
        if (scalar(__med2s_ns) > 0) {
            qui replace `touse' = 0 if `sing'
            local more = 1
            while (`more' == 1) {
                mata: st_numscalar("__med2s_nid", _med2s_flag_nosupp("`absorb'", "`treatment'", "`touse'", "", "`noid'"))
                if (scalar(__med2s_nid) > 0) qui replace `touse' = 0 if `noid'
                else local more = 0
            }
            capture scalar drop __med2s_nid
            if ("`covars'" != "") {
                fvrevar `covars' if `touse'
                local Qvars "`r(varlist)'"
            }
        }
        capture scalar drop __med2s_ns
    }
    * 1.0.0: identification screen, as in med2s_firststage
    tempvar unid
    qui gen byte `unid' = 0
    mata: st_numscalar("__med2s_nunid", _med2s_flag_unid("`Qvars'", "`absorb'", "`treatment'", "`touse'", `tolerance', `maxiter', "`unid'"))
    local nunid = scalar(__med2s_nunid)
    capture scalar drop __med2s_nunid
    if (`nunid' > 0) qui replace `touse' = 0 if `unid'
    qui gen double `adj' = .
    tempname R
    mata: st_matrix("`R'", _med2s_att("`varlist'", "`Qvars'", "`absorb'", "`treatment'", "`touse'", "`cluster'", "`wvar'", `tolerance', `maxiter', "`adj'"))
    capture scalar drop __med2s_rmax
    return scalar b    = `R'[1,1]
    return scalar se   = `R'[1,2]
    return scalar G    = `R'[1,3]
    return scalar rmax = `R'[1,4]
    return scalar nunid = `nunid'
end


*==============================================================================
* Unit-trend test: unit-trend content of untreated-row residuals (as in
*   med2s_trenddiag r3.2,
*   plus p-values). Rows in `if' are the untreated estimation rows.
*   p: F(q, n_u - 2q) when every cluster holds one unit with a slope (or no
*   cluster() is given); otherwise the cluster-robust t (4.1, see header).
*==============================================================================
program define _med2s_trend, rclass sortpreserve
    syntax [if], UY(varname numeric) UM(varname numeric) UNITvar(varname numeric) ///
        TIMEvar(varname numeric) [CLUSTER(varname numeric) WVAR(varname numeric)]
    marksample touse, novarlist
    local urows `touse'
    local uwt ""
    if ("`wvar'" != "") local uwt "[aw=`wvar']"
    foreach s in trend_m_share trend_y_share trend_m_f trend_y_f trend_m_p trend_y_p trend_m_q trend_m_dfr ///
        trend_corr trend_slope trend_nunits trend_G trend_m_t trend_y_t {
        local `s' = .
    }
    local trend_ref = 0
    tempvar tbar dt sxx utag slopeM slopeY
    qui by `unitvar', sort: egen double `tbar' = mean(cond(`urows', `timevar', .))
    qui gen double `dt' = `timevar' - `tbar' if `urows'
    qui by `unitvar': egen double `sxx' = total(cond(`urows', `dt'^2, 0))
    qui by `unitvar': gen byte `utag' = (_n == 1) & `sxx' > 0 & !missing(`sxx')

    foreach v in M Y {
        if ("`v'" == "M") local rv `um'
        else              local rv `uy'
        tempvar rbar dr sxy sl sse dr2
        qui by `unitvar', sort: egen double `rbar' = mean(cond(`urows', `rv', .))
        qui gen double `dr' = `rv' - `rbar' if `urows'
        qui by `unitvar': egen double `sxy' = total(cond(`urows', `dt'*`dr', 0))
        qui gen double `sl' = `sxy'/`sxx' if `sxx' > 0
        qui gen double `sse' = `sl'^2 * `sxx' if `utag'
        qui summarize `sse' if `utag', meanonly
        local ESS = r(sum)
        qui count if `utag'
        local q = r(N)
        qui gen double `dr2' = `dr'^2 if `urows'
        qui summarize `dr2' if `urows', meanonly
        local TSS = r(sum)
        qui count if `urows'
        local nur = r(N)
        local lv = lower("`v'")
        if (`TSS' > 0 & `q' > 0) {
            local trend_`lv'_share = `ESS'/`TSS'
            local dfr = `nur' - 2*`q'
            if (`dfr' > 0 & `TSS' > `ESS') {
                local trend_`lv'_f = (`ESS'/`q') / ((`TSS' - `ESS')/`dfr')
                local trend_`lv'_p = Ftail(`q', `dfr', `trend_`lv'_f')
                if ("`lv'" == "m") {
                    local trend_m_q   = `q'
                    local trend_m_dfr = `dfr'
                }
                *-> 4.1 cluster-robust t when clusters hold several units
                if ("`cluster'" != "") {
                    tempvar zi cg nz ctag cd2
                    local s2 = (`TSS' - `ESS')/`dfr'
                    qui gen double `zi' = `sse'/`s2' - 1 if `utag'
                    qui bysort `cluster': egen double `cg' = total(`zi')
                    qui by `cluster': egen long `nz' = total(!missing(`zi'))
                    qui by `cluster': gen byte `ctag' = (_n == 1) & `nz' > 0
                    qui count if `ctag'
                    local G = r(N)
                    if (`G' > 1 & `G' < `q') {
                        qui summarize `cg' if `ctag', meanonly
                        local S = r(sum)
                        local Cbar = r(mean)
                        qui gen double `cd2' = (`cg' - `Cbar')^2 if `ctag'
                        qui summarize `cd2', meanonly
                        local V = `G'/(`G' - 1) * r(sum)
                        if (`V' > 0) {
                            local trend_`lv'_t = `S'/sqrt(`V')
                            local trend_`lv'_p = ttail(`G' - 1, `trend_`lv'_t')
                            local trend_ref = 1
                            local trend_G = `G'
                        }
                    }
                    drop `zi' `cg' `nz' `ctag'
                    capture drop `cd2'
                }
            }
        }
        qui gen double `slope`v'' = `sl' if `utag'
        drop `rbar' `dr' `sxy' `sl' `sse' `dr2'
    }
    qui count if `utag'
    local trend_nunits = r(N)
    if (`trend_nunits' > 2) {
        qui correlate `slopeM' `slopeY' if `utag' `uwt'
        if (r(N) > 2) local trend_corr = r(rho)
        capture qui regress `slopeY' `slopeM' if `utag' `uwt'
        if (!_rc) local trend_slope = _b[`slopeM']
    }
    foreach s in trend_m_share trend_y_share trend_m_f trend_y_f trend_m_p trend_y_p trend_m_q trend_m_dfr ///
        trend_corr trend_slope trend_nunits trend_ref trend_G trend_m_t trend_y_t {
        return scalar `s' = ``s''
    }
end


*==============================================================================
* Joint-growth test: event-time shape of the a-path and of the residual
*   direct effect (as in med2s_trenddiag r3.2; point values unchanged in 4.2)
*     a_e   = mean(uM | treated, e) - mean(uM | untreated)
*     tot_e = mean(uY | treated, e) - mean(uY | untreated)
*     nde_e = tot_e - b_adj * a_e
*   4.2: genet(newvar) stores the event time on the rows the profiles use
*   (missing elsewhere), for _med2s_growthse.
*==============================================================================
program define _med2s_growth, rclass sortpreserve
    syntax , UY(varname numeric) UM(varname numeric) TRROWS(varname) UROWS(varname) ///
        TOUSE(varname) TREATment(varname) UNITvar(varname numeric) TIMEvar(varname numeric) ///
        BADJ(real) MINSUPP(real) [GENET(name) WVAR(varname numeric)]
    local wt ""
    if ("`wvar'" != "") local wt "[aw=`wvar']"
    foreach s in growth_ne growth_a_slope growth_nde_slope growth_a_rate growth_nde_rate growth_a_mean growth_nde_mean {
        local `s' = .
    }
    if ("`genet'" != "") qui gen double `genet' = .
    tempvar tix aix et
    qui egen long `tix' = group(`timevar') if `touse'
    qui by `unitvar', sort: egen long `aix' = min(cond(`touse' & `treatment'==1, `tix', .))
    qui gen double `et' = `tix' - `aix' if `touse' & !missing(`aix')

    qui summarize `um' if `urows' `wt', meanonly
    local uMbar0 = r(mean)
    qui summarize `uy' if `urows' `wt', meanonly
    local uYbar0 = r(mean)

    tempvar etagu nunit_e a_e tot_e keep etag nk
    qui bysort `et' `unitvar': gen byte `etagu' = (_n == 1) & `trrows' & `et' >= 0
    qui bysort `et': egen long `nunit_e' = total(`etagu')
    qui summarize `nunit_e' if `trrows' & `et' == 0, meanonly
    local n0 = r(mean)

    if (`n0' < . & `n0' > 0 & `badj' < .) {
        qui gen byte `keep' = `trrows' & `et' >= 0 & `nunit_e' >= `minsupp'*`n0'
        if ("`wvar'" == "") {
            qui bysort `et': egen double `a_e'   = mean(cond(`keep', `um', .))
            qui bysort `et': egen double `tot_e' = mean(cond(`keep', `uy', .))
        }
        else {
            * weighted means per event time (missing where no kept row)
            tempvar sw swm swy
            qui bysort `et': egen double `sw'  = total(cond(`keep', `wvar', .))
            qui by `et': egen double `swm' = total(cond(`keep', `wvar'*`um', .))
            qui by `et': egen double `swy' = total(cond(`keep', `wvar'*`uy', .))
            qui by `et': egen long `nk' = total(`keep')
            qui gen double `a_e'   = `swm'/`sw' if `nk' > 0
            qui gen double `tot_e' = `swy'/`sw' if `nk' > 0
        }
        * 1.0.0: tag the first KEPT row of each event time (dev 4.x tagged the
        * first row, which drops the event time when that row was screened out)
        qui bysort `et' `keep': gen byte `etag' = (_n == 1) & `keep' & ///
            !missing(`a_e') & !missing(`tot_e')
        qui count if `etag'
        local growth_ne = r(N)
        if ("`genet'" != "") qui replace `genet' = `et' if `keep' & !missing(`a_e') & !missing(`tot_e')
        if (`growth_ne' >= 3) {
            tempvar aa nde
            qui gen double `aa'  = `a_e' - `uMbar0' if `etag'
            qui gen double `nde' = (`tot_e' - `uYbar0') - `badj'*`aa' if `etag'
            qui summarize `aa' if `etag', meanonly
            local growth_a_mean = r(mean)
            qui summarize `nde' if `etag', meanonly
            local growth_nde_mean = r(mean)
            capture qui regress `aa' `et' if `etag'
            if (!_rc) local growth_a_slope = _b[`et']
            capture qui regress `nde' `et' if `etag'
            if (!_rc) local growth_nde_slope = _b[`et']
            if (`growth_a_slope' < . & abs(`growth_a_mean') > 1e-8) ///
                local growth_a_rate = `growth_a_slope'/abs(`growth_a_mean')
            if (`growth_nde_slope' < . & abs(`growth_nde_mean') > 1e-8) ///
                local growth_nde_rate = `growth_nde_slope'/abs(`growth_nde_mean')
        }
    }
    foreach s in growth_ne growth_a_slope growth_nde_slope growth_a_rate growth_nde_rate growth_a_mean growth_nde_mean {
        return scalar `s' = ``s''
    }
end


*==============================================================================
* dev 4.2  Joint-growth slopes with the did2s first-stage-corrected cluster SE.
*   Refits the Y and M first stages on the estimation rows (identical to the profiles':
*   the rows are the same and the first stage uses only their untreated
*   part), builds one second-stage dummy per event time in et() and returns
*   the slope contrasts and their SEs from _med2s_growthes (med2s.mata 4.2).
*==============================================================================
program define _med2s_growthse, rclass
    syntax , YVAR(varname numeric) MVAR(varname numeric) EST(varname) ///
        TREATment(varname) ABSorb(varlist numeric) CLUSTER(varname numeric) ///
        ET(varname) BADJ(real) [COVars(varlist fv) COVARSM(varlist fv) ///
        PSIB(string) TOLerance(real 1e-12) MAXITer(integer 2000) WVAR(string)]
    local qy ""
    local qm ""
    if ("`covars'" != "") {
        fvrevar `covars' if `est'
        local qy "`r(varlist)'"
    }
    if ("`covarsm'" != "") {
        fvrevar `covarsm' if `est'
        local qm "`r(varlist)'"
    }
    tempvar ay am
    qui gen double `ay' = .
    qui gen double `am' = .
    tempname R
    mata: st_matrix("`R'", _med2s_growthes("`yvar'", "`mvar'", "`qy'", "`qm'", "`absorb'", ///
        "`treatment'", "`est'", "`cluster'", "`et'", "`wvar'", `badj', `tolerance', `maxiter', "`ay'", "`am'", "`psib'"))
    capture scalar drop __med2s_rmax
    return scalar a_slope   = `R'[1,1]
    return scalar a_se      = `R'[1,2]
    return scalar nde_slope = `R'[1,3]
    return scalar nde_se    = `R'[1,4]
    return scalar K         = `R'[1,5]
    return scalar G         = `R'[1,6]
    return scalar rmax      = `R'[1,7]
    return scalar nde_se_fixed = `R'[1,8]
    return scalar b_se      = `R'[1,9]
    return scalar nde_bcov  = `R'[1,10]
end


*==============================================================================
* dev 4.3  Row-level influence of the adjusted b-path on itself, for the delta-
*   method term of the NDE-slope SE.
*   b = (c1 - c0)/(v1 - v0): c, v = within-unit (x-partialled) covariance and
*   variance of (uY, uM) over df = n - q, on treated rows (1) and on the
*   placebo rows (0) of a first stage refitted without them -- rebuilt here
*   exactly as med2s builds them (same rows, same _med2s_pmom arithmetic).
*   Influence of a row (so that b - b0 ~ sum of influences):
*     treated:  [ ry*rm - b*rm^2 - mean1(ry*rm - b*rm^2) ] / (df1 * d)
*     placebo: -[ ry*rm - b*rm^2 - mean0(ry*rm - b*rm^2) ] / (df0 * d)
*   d = v1 - v0; 0 on every other row. The first-stage residuals are treated
*   as data (as in the signal test's se(d)). Returns r(b) (to be checked
*   against med2s's b), r(v1) r(v0) r(n1) r(n0).
*   1.1.0 wvar(): the moments are med2s's weighted ones (weighted sums over
*   the weighted df of _med2s_pmom), each influence carries the row's weight,
*   and the centring uses weighted means.
*==============================================================================
program define _med2s_bpsi, rclass
    syntax , OUTcome(varname numeric) MEDiator(varname numeric) ABSorb(varlist numeric) ///
        TREATment(varname) UNITvar(varname numeric) TIMEvar(varname numeric) ///
        TOUSE(varname) UY(varname numeric) UM(varname numeric) GEN(name) ///
        [X(varlist numeric) COVars(varlist fv) COVARSM(varlist fv) ///
         ANTicipation(integer 0) ADJGAP(integer 1) ADJK(integer 3) KEEPSINGletons ///
         WVAR(varname numeric)]
    local wt ""
    local wopt ""
    local wm ""
    if ("`wvar'" != "") {
        local wt "[aw=`wvar']"
        local wopt "wvar(`wvar')"
        local wm "`wvar'*"
    }
    qui gen double `gen' = 0 if `touse'
    local b = .
    tempvar est trrows Dp uYp uMp estp plrows rm1 ry1 rm0 ry0 z
    qui gen byte `est'    = `touse' & !missing(`uy') & !missing(`um')
    qui gen byte `trrows' = `est' & `treatment' == 1
    _med2s_pseudotreat if `touse', treatment(`treatment') unitvar(`unitvar') ///
        timevar(`timevar') gap(`=`adjgap'+`anticipation'') k(`adjk') gen(`Dp')
    qui count if `touse' & `treatment'==0 & `Dp'==1
    if (r(N) == 0) {
        return scalar b = .
        exit
    }
    quietly med2s_firststage `outcome' if `touse' & `treatment'==0 `wt', absorb(`absorb') ///
        treatment(`Dp') covars(`covars') gen(`uYp') `keepsingletons'
    quietly med2s_firststage `mediator' if `touse' & `treatment'==0 `wt', absorb(`absorb') ///
        treatment(`Dp') covars(`covarsm') gen(`uMp') `keepsingletons'
    qui gen byte `estp'   = `touse' & `treatment'==0 & !missing(`uYp') & !missing(`uMp')
    qui gen byte `plrows' = `estp' & `Dp'==1

    * partialled residuals: rm from (uy, um); ry by swapping roles
    _med2s_pmom if `trrows', uy(`uy') um(`um') unitvar(`unitvar') x(`x') nose genrm(`rm1') `wopt'
    local n1 = r(n)
    local df1 = r(df)
    _med2s_pmom if `trrows', uy(`um') um(`uy') unitvar(`unitvar') x(`x') nose genrm(`ry1') `wopt'
    _med2s_pmom if `plrows', uy(`uYp') um(`uMp') unitvar(`unitvar') x(`x') nose genrm(`rm0') `wopt'
    local n0 = r(n)
    local df0 = r(df)
    _med2s_pmom if `plrows', uy(`uMp') um(`uYp') unitvar(`unitvar') x(`x') nose genrm(`ry0') `wopt'

    tempvar pxy1 pxx1 pxy0 pxx0
    qui gen double `pxy1' = `wm'`ry1'*`rm1' if `trrows'
    qui gen double `pxx1' = `wm'`rm1'^2     if `trrows'
    qui gen double `pxy0' = `wm'`ry0'*`rm0' if `plrows'
    qui gen double `pxx0' = `wm'`rm0'^2     if `plrows'
    foreach v in pxy1 pxx1 pxy0 pxx0 {
        qui summarize ``v'', meanonly
        local S_`v' = r(sum)
    }
    local v1 = `S_pxx1'/`df1'
    local v0 = `S_pxx0'/`df0'
    local d  = `v1' - `v0'
    if (`df1' > 0 & `df0' > 0 & `d' > 0 & `d' < .) {
        local b = (`S_pxy1'/`df1' - `S_pxy0'/`df0')/`d'
        if ("`wvar'" == "") {
            qui gen double `z' = `pxy1' - `b'*`pxx1' if `trrows'
            qui summarize `z', meanonly
            qui replace `gen' = (`z' - r(mean))/(`df1'*`d') if `trrows'
            drop `z'
            qui gen double `z' = `pxy0' - `b'*`pxx0' if `plrows'
            qui summarize `z', meanonly
            qui replace `gen' = -(`z' - r(mean))/(`df0'*`d') if `plrows'
        }
        else {
            * pxy, pxx carry w: z/w is the row's term, centred at its weighted mean
            qui gen double `z' = (`pxy1' - `b'*`pxx1')/`wvar' if `trrows'
            qui summarize `z' if `trrows' `wt', meanonly
            qui replace `gen' = `wvar'*(`z' - r(mean))/(`df1'*`d') if `trrows'
            drop `z'
            qui gen double `z' = (`pxy0' - `b'*`pxx0')/`wvar' if `plrows'
            qui summarize `z' if `plrows' `wt', meanonly
            qui replace `gen' = -`wvar'*(`z' - r(mean))/(`df0'*`d') if `plrows'
        }
    }
    return scalar b  = `b'
    return scalar v1 = `v1'
    return scalar v0 = `v0'
    return scalar n1 = `n1'
    return scalar n0 = `n0'
end


*==============================================================================
* Cluster counts on the rows in `if'.
*==============================================================================
program define _med2s_clusters, rclass sortpreserve
    syntax [if], CLUSTER(varname numeric) UNITvar(varname numeric) TREATment(varname) ///
        [WVAR(varname numeric)]
    marksample touse, novarlist
    tempvar ctag utag nrow ctr share2 nclu
    qui by `cluster' `touse', sort: gen byte `ctag' = (_n == 1) & `touse'
    qui count if `ctag'
    local G = r(N)
    if ("`wvar'" == "") {
        qui by `cluster': egen long `nrow' = total(`touse')
    }
    else {
        * 1.1.0: weighted, the shares are weight shares
        qui by `cluster': egen double `nrow' = total(cond(`touse', `wvar', 0))
    }
    qui by `cluster': egen byte `ctr' = max(`touse' & `treatment'==1)
    qui count if `ctag' & `ctr'
    local Gt = r(N)
    if ("`wvar'" == "") {
        qui count if `touse'
        local n = r(N)
    }
    else {
        qui summarize `wvar' if `touse', meanonly
        local n = r(sum)
    }
    qui gen double `share2' = (`nrow'/`n')^2 if `ctag'
    qui summarize `share2', meanonly
    local hhi = r(sum)
    qui by `unitvar' `touse', sort: gen byte `utag' = (_n == 1) & `touse'
    qui count if `utag'
    local units = r(N)
    * nesting: each unit in exactly one cluster
    tempvar cmin cmax
    qui by `unitvar': egen double `cmin' = min(cond(`touse', `cluster', .))
    qui by `unitvar': egen double `cmax' = max(cond(`touse', `cluster', .))
    qui count if `touse' & `cmin' != `cmax'
    local nested = (r(N) == 0)
    return scalar G         = `G'
    return scalar G_treated = `Gt'
    return scalar units     = `units'
    return scalar hhi       = `hhi'
    return scalar G_eff     = 1/`hhi'
    return scalar nested    = `nested'
end
