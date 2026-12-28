*! _med2s_multi 1.1.0  2026-12-28  med2s package
*  1.1.0  (2026-12-28, review) only an omitted mediator makes the unadjusted
*         b-path missing; an x() variable that areg omits (e.g. constant within
*         unit, so absorbed) is left out, as with one mediator (it made every b
*         missing). With lean and adjust(placebo) (bootstrap reps, which never
*         return the unadjusted values) the areg is skipped. Mediators: header
*         abbreviated to fit; sigcrit(off) note no longer prints "t < .".
*  1.1.0  (2026-12-28) at most 9 mediators (the draws' moment names S1_jl need
*         one digit per index).
*  1.1.0  (2026-12-28) the unadjusted joint b-path is missing (every mediator) when
*         areg omits a mediator or an x() variable: the slopes are not
*         identified (Ted, 2026-12-28; Python likewise).
*  1.1.0  (2026-12-28, branch multimed) new. med2s with two or more mediators,
*         called by med2s when mediator() names more than one variable (with
*         one, med2s runs its own code, unchanged). Ported from med2s-py's
*         med2s_multi (prototype, branch multimed) and tested against its
*         values (tests/test_med2s_multi.do). Design: the multi-mediator
*         design note, sections 1-2.
*
*  ESTIMATOR (K mediators)
*    first stages  one per variable (Y, M1..MK), untreated rows, as med2s
*    total         mean of uY over treated rows
*    a_k           mean(uMk | D=1) - mean(uMk | D=0)  (each a total effect)
*    b             (S1 - S0)^-1 (c1 - c0): S = K x K within-unit covariance
*                  matrix of the uM, c = their within covariances with uY, on
*                  treated rows (1) and placebo rows (0, refitted first
*                  stages). Defined only when S1 - S0 is positive definite.
*    effects       NIE_k = a_k b_k, NIE = sum, NDE = total - NIE
*  Flags (labels only): joint t = lambda_min(S1 - S0)/se; per mediator
*  t_k = s_k/se_k, s_k = 1/[(S1 - S0)^-1]_kk. Both SEs from the row influence
*  of the moments, clustered as med2s's se(d) (Mata _med2s_mjoint).
*
*  RETURNS. Joint values keep med2s's names: total total_se dev_nie dev_nde
*  dev_nie_unadj dev_nde_unadj N ntreat pl_n sig_G lowsignal (joint flag) and
*  the counts. New: K, pd (b defined), sig_lam sig_lam_se sig_lam_t. Per
*  mediator k (its position in mediator()): a_k b_dev_k dev_nie_k
*  b_dev_unadj_k b_dev_unadj_se_k dev_nie_unadj_k sig_s_k sig_se_k sig_t_k
*  lowsignal_k sshare_k. Matrices S1 S0 c1 c0. med2s's single-mediator names
*  (a, b_dev, sig_t, sig_d, mom_v1, ...) are not returned. Refused with K > 1:
*  version(levels|both) and minsignal() (no K > 1 meaning).
program define _med2s_multi, rclass sortpreserve
    syntax [if] [in] [pweight aweight], OUTcome(varname numeric) MEDiator(varlist numeric) ///
        ABSorb(varlist numeric) TREATment(varname) [ CLUSTER(varname) ///
        X(varlist numeric) VERSION(string) BPATH(string) ///
        ADJUST(string) ADJGAP(integer 1) ADJK(integer 3) MINSIGNAL(real 0) ///
        SIGCRIT(string) UNITvar(varname numeric) TIMEvar(varname numeric) ///
        GENest(name) QUIetly COVars(varlist fv) COVARSM(varlist fv) ///
        LEAN ANTicipation(integer 0) KEEPSINGletons ]

    _med2s_mata
    _med2s_parsesig `"`sigcrit'"'
    local sigc = r(c)
    local ksopt ""
    if ("`keepsingletons'" != "") local ksopt keepsingletons
    if ("`covarsm'" == "") local covarsm "`covars'"
    local K : word count `mediator'
    local udup : list uniq mediator
    local nudup : word count `udup'
    if (`K' > 9) {
        display as error "mediator(): at most 9 mediators"
        exit 198
    }
    if (`nudup' < `K' | `: list outcome in mediator') {
        display as error "mediator(): the variables must be distinct and must not include the outcome"
        exit 198
    }

    if (!inlist(lower("`bpath'"), "", "within")) {
        display as error "bpath() was removed: the b-path is always within-unit."
        exit 198
    }
    local version = lower("`version'")
    if ("`version'" == "") local version dev
    if ("`version'" != "dev") {
        display as error "version(`version') is available with one mediator only"
        exit 198
    }
    if (`minsignal' != 0) {
        display as error "minsignal() is available with one mediator only"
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

    local wt ""
    local wv ""
    if ("`weight'" != "") {
        tempvar wv
        _med2s_wcheck, touse(`touse') unitvar(`unitvar') wexp(`"`exp'"') gen(`wv') cmd(med2s)
        local wt "[aw=`wv']"
    }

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

    *-> first stages: Y, then each mediator; counts are the max over them
    tempvar uY est tr ctl
    med2s_firststage `outcome' if `touse' `wt', absorb(`absorb') treatment(`treatment') ///
        covars(`covars') gen(`uY') quietid `ksopt'
    local R_unid_n = r(nunid)
    local R_sing_n = r(nsingle)
    local R_sing_lost = r(nsingle_tr)
    local uM ""
    forvalues k = 1/`K' {
        local m : word `k' of `mediator'
        tempvar u`k'
        med2s_firststage `m' if `touse' `wt', absorb(`absorb') treatment(`treatment') ///
            covars(`covarsm') gen(`u`k'') quietid `ksopt'
        local R_unid_n = max(`R_unid_n', r(nunid))
        local R_sing_n = max(`R_sing_n', r(nsingle))
        local R_sing_lost = max(`R_sing_lost', r(nsingle_tr))
        local uM `uM' `u`k''
    }
    qui gen byte `est' = `touse' & !missing(`uY')
    foreach u of local uM {
        qui replace `est' = 0 if missing(`u')
    }
    qui gen byte `tr'  = `est' & `treatment'==1
    qui gen byte `ctl' = `est' & `treatment'==0
    qui count if `est'
    local Nest = r(N)
    qui count if `tr'
    local ntreat = r(N)
    if (`ntreat' == 0) {
        display as error "no treated rows in the estimation sample"
        exit 2000
    }

    *-> total (as _med2s_core)
    if ("`wv'" == "") {
        qui summarize `uY' if `tr'
        local R_total = r(mean)
        local VTOT = r(Var)/r(N)
    }
    else {
        tempvar tw twy
        qui gen double `tw'  = `wv' if `tr'
        qui gen double `twy' = `wv'*`uY' if `tr'
        qui summarize `tw', meanonly
        local SW = r(sum)
        qui summarize `twy', meanonly
        local R_total = r(sum)/`SW'
        qui replace `twy' = (`tw'*(`uY' - `R_total'))^2 if `tr'
        qui summarize `twy', meanonly
        local VTOT = r(sum)/`SW'^2 * `ntreat'/(`ntreat' - 1)
    }
    local R_total_se = sqrt(`VTOT')

    *-> a-paths (as _med2s_core, per mediator)
    forvalues k = 1/`K' {
        if ("`x'" == "") {
            qui summarize `u`k'' if `tr' `wt', meanonly
            local a1 = r(mean)
            qui summarize `u`k'' if `ctl' `wt', meanonly
            local R_a_`k' = `a1' - r(mean)
        }
        else {
            qui reg `u`k'' `treatment' `x' if `est' `wt'
            local R_a_`k' = _b[`treatment']
        }
    }

    *-> unadjusted joint within b-path: areg uY on uM1..uMK (x) over treated rows
    local vce ""
    if ("`cluster'" != "") local vce vce(cluster `cluster')
    *   A rank-deficient design (e.g. M2 = 2 M1 + c) does not identify the
    *   per-mediator slopes: areg would omit a mediator and report 0. Then
    *   every b_dev_unadj_k is missing, and so is what is built on it. An
    *   omitted x() variable does not matter (areg leaves it out, as med2s).
    *   Bootstrap reps (lean) with adjust(placebo) never use these: skipped.
    local doareg = !("`lean'" != "" & "`adjust'" == "placebo")
    local nomit = 0
    if (`doareg') {
        qui areg `uY' `uM' `x' if `tr' `wt', absorb(`unitvar') `vce'
        tempname om
        _ms_omit_info e(b)
        matrix `om' = r(omit)
        forvalues k = 1/`K' {
            local nomit = `nomit' + `om'[1, `k']
        }
    }
    forvalues k = 1/`K' {
        local R_b_dev_unadj_`k' = .
        local R_b_dev_unadj_se_`k' = .
        if (`doareg' & `nomit' == 0) {
            local R_b_dev_unadj_`k' = _b[`u`k'']
            local R_b_dev_unadj_se_`k' = _se[`u`k'']
            if ("`lean'" != "") local R_b_dev_unadj_se_`k' = .
        }
        local R_b_dev_`k' = `R_b_dev_unadj_`k''
    }

    foreach s in pl_n sig_lam sig_lam_se sig_lam_t sig_G lowsignal pd ///
        pl_unid_n pl_sing_n pl_sing_lost {
        local R_`s' = .
    }
    forvalues k = 1/`K' {
        foreach s in sig_s sig_se sig_t lowsignal sshare {
            local R_`s'_`k' = .
        }
    }
    local hasmom = 0
    tempname mS1 mS0 mc1 mc0 mb msig mssh mJ

    *==========================================================================
    * PLACEBO-MOMENT ADJUSTMENT (joint)
    *==========================================================================
    if ("`adjust'" == "placebo") {
        tempvar Dp uYp estp plrows clid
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
        local uMp ""
        forvalues k = 1/`K' {
            local m : word `k' of `mediator'
            tempvar p`k'
            med2s_firststage `m' if `touse' & `treatment'==0 `wt', absorb(`absorb') ///
                treatment(`Dp') covars(`covarsm') gen(`p`k'') quietid `ksopt'
            local R_pl_unid_n = max(`R_pl_unid_n', r(nunid))
            local R_pl_sing_n = max(`R_pl_sing_n', r(nsingle))
            local R_pl_sing_lost = max(`R_pl_sing_lost', r(nsingle_tr))
            local uMp `uMp' `p`k''
        }
        qui gen byte `estp' = `touse' & `treatment'==0 & !missing(`uYp')
        foreach u of local uMp {
            qui replace `estp' = 0 if missing(`u')
        }
        qui gen byte `plrows' = `estp' & `Dp'==1
        qui count if `plrows'
        local R_pl_n = r(N)
        local clv "`cluster'"
        if ("`clv'" == "") local clv `unitvar'
        qui egen long `clid' = group(`clv') if `tr' | `plrows'

        mata: _med2s_mjoint("`uY'", "`uM'", "`tr'", "`uYp'", "`uMp'", "`plrows'", ///
            "`unitvar'", "`x'", "`wv'", "`clid'", "`mS1' `mS0' `mc1' `mc0' `mb' `msig' `mssh' `mJ'")
        local R_sig_lam    = `mJ'[1, 1]
        local R_sig_lam_se = `mJ'[1, 2]
        local R_sig_lam_t  = `mJ'[1, 3]
        local R_sig_G      = `mJ'[1, 4]
        local R_pd         = `mJ'[1, 5]
        local hasmom       = `mJ'[1, 6]
        forvalues k = 1/`K' {
            local R_b_dev_`k' = `mb'[`k', 1]
            local R_sig_s_`k'  = `msig'[`k', 1]
            local R_sig_se_`k' = `msig'[`k', 2]
            local R_sig_t_`k'  = `msig'[`k', 3]
            local R_sshare_`k' = `mssh'[`k', 1]
        }
        *-> flags. No b without a positive-definite S1 - S0, whatever t says.
        *   sigcrit(off): as med2s, only an undefined signal share flags.
        if (`sigc' < .) {
            local ok = (`R_pd' == 1)
            local R_lowsignal = !(`ok' & `R_sig_lam_t' < . & `R_sig_lam_t' >= `sigc')
            forvalues k = 1/`K' {
                local R_lowsignal_`k' = !(`ok' & `R_sig_t_`k'' < . & `R_sig_t_`k'' >= `sigc')
            }
        }
        else {
            local R_lowsignal = 0
            forvalues k = 1/`K' {
                local R_lowsignal_`k' = (`R_sshare_`k'' >= .)
                if (`R_lowsignal_`k'') local R_lowsignal = 1
            }
        }
    }

    *-> effects
    local R_dev_nie = 0
    local R_dev_nie_unadj = 0
    forvalues k = 1/`K' {
        local R_dev_nie_`k' = `R_a_`k'' * `R_b_dev_`k''
        local R_dev_nie_unadj_`k' = `R_a_`k'' * `R_b_dev_unadj_`k''
        local R_dev_nie = `R_dev_nie' + `R_dev_nie_`k''
        local R_dev_nie_unadj = `R_dev_nie_unadj' + `R_dev_nie_unadj_`k''
    }
    local R_dev_nde = `R_total' - `R_dev_nie'
    local R_dev_nde_unadj = `R_total' - `R_dev_nie_unadj'

    if ("`genest'" != "") {
        capture drop `genest'
        qui gen byte `genest' = `est'
    }

    *==========================================================================
    * DISPLAY
    *==========================================================================
    if (`show') {
        local ncl = .
        if ("`cluster'" != "") {
            _med2s_nlev `cluster' if `est'
            local ncl = r(n)
        }
        display as txt _n "Mediation, two-stage DiD, `K' mediators" _col(49) "Number of obs" _col(67) "= " as res %10.0fc `Nest'
        display as txt "Outcome:   " as res abbrev("`outcome'", 32) as txt _col(49) "Treated rows" _col(67) "= " as res %10.0fc `ntreat'
        display as txt "Mediators: " as res cond(strlen("`mediator'") > 36, substr("`mediator'", 1, 33) + "...", "`mediator'")
        display as txt "Treatment: " as res abbrev("`treatment'", 32) _c
        if (`ncl' < .) display as txt _col(49) "Clusters" _col(67) "= " as res %10.0fc `ncl'
        else display ""
        if ("`weight'" != "") display as txt _col(49) "Weights" _col(67) "= " as res %10s "`weight'"
        display as txt "{hline 13}{c TT}{hline 64}"
        display as txt _col(14) "{c |}" %11s "Estimate"
        display as txt "{hline 13}{c +}{hline 64}"
        _med2s_trow "Total" `R_total'
        _med2s_trow "NIE"   `R_dev_nie'
        _med2s_trow "NDE"   `R_dev_nde'
        display as txt "{hline 13}{c +}{hline 64}"
        display as txt %12s "Mediator" " {c |}" %11s "a-path" %11s "b-path" %11s "NIE" _c
        if ("`adjust'" == "placebo") display as txt %11s "t"
        else display ""
        display as txt "{hline 13}{c +}{hline 64}"
        forvalues k = 1/`K' {
            local m : word `k' of `mediator'
            local lab = abbrev("`m'", 12)
            if ("`adjust'" == "placebo") _med2s_trow "`lab'" `R_a_`k'' `R_b_dev_`k'' `R_dev_nie_`k'' `R_sig_t_`k'', fmt(%9.0g %9.0g %9.0g %9.2f)
            else _med2s_trow "`lab'" `R_a_`k'' `R_b_dev_`k'' `R_dev_nie_`k''
        }
        display as txt "{hline 13}{c BT}{hline 64}"
        if ("`adjust'" == "placebo") {
            display as txt "Joint placebo-adjusted b (gap `adjgap', k `adjk'). Joint t = " ///
                as res strtrim(string(`R_sig_lam_t', "%4.2f")) as txt ". Inference: med2s_ci."
            if (`R_pl_n' == 0) display as error "b-path undefined (no placebo rows left): NIE and NDE are not identified."
            else if (`R_pd' != 1) display as error "b-path undefined (S1 - S0 not positive definite): NIE and NDE are not identified."
            else if (`R_lowsignal') {
                if (`sigc' < .) display as error "Joint NIE not identified (joint t < `sigc')."
                else display as error "Joint NIE not identified (a signal share is undefined)."
            }
            else {
                local lowk ""
                forvalues k = 1/`K' {
                    if (`R_lowsignal_`k'') local lowk `lowk' `: word `k' of `mediator''
                }
                if ("`lowk'" != "" & `sigc' < .) display as error "Not identified separately (t < `sigc'):`lowk'. The joint NIE is."
                if ("`lowk'" != "" & `sigc' >= .) display as error "Not identified separately (signal share undefined):`lowk'. The joint NIE is."
                if (`R_sig_G' < 100 & `sigc' < .) display as txt "Fewer than 100 clusters: the t flags are liberal."
            }
            if (`R_pl_sing_n' < . & `R_pl_sing_n' > 0) {
                display as txt "Placebo refit: " as res `R_pl_sing_n' as txt " singleton row(s) dropped, " ///
                    as res `R_pl_sing_lost' as txt " placebo row(s) lost."
            }
        }
        else {
            display as txt "Unadjusted joint b. Inference: med2s_ci."
            display as error "adjust(none): b-path biased toward the mediators' ordinary variation."
        }
        if (`R_sing_n' > 0) {
            display as txt "Singletons: " as res `R_sing_n' as txt " row(s) dropped, " ///
                as res `R_sing_lost' as txt " treated row(s) lost."
        }
        if (`R_unid_n' > 0 | (`R_pl_unid_n' < . & `R_pl_unid_n' > 0)) {
            local nu = `R_unid_n' + cond(`R_pl_unid_n' < ., `R_pl_unid_n', 0)
            display as txt "Not identified: " as res `nu' as txt " treated/placebo row(s) dropped; see {help med2s##identification:help med2s}."
        }
    }

    *-> returns
    if (`hasmom') {
        foreach s in S1 S0 {
            matrix rownames `m`s'' = `mediator'
            matrix colnames `m`s'' = `mediator'
            return matrix `s' = `m`s''
        }
        foreach s in c1 c0 {
            matrix rownames `m`s'' = `mediator'
            return matrix `s' = `m`s''
        }
    }
    foreach s in total total_se dev_nie dev_nde dev_nie_unadj dev_nde_unadj pl_n ///
        sig_lam sig_lam_se sig_lam_t sig_G lowsignal pd unid_n pl_unid_n ///
        sing_n sing_lost pl_sing_n pl_sing_lost antic_n {
        return scalar `s' = `R_`s''
    }
    forvalues k = 1/`K' {
        foreach s in a b_dev dev_nie b_dev_unadj b_dev_unadj_se dev_nie_unadj ///
            sig_s sig_se sig_t lowsignal sshare {
            return scalar `s'_`k' = `R_`s'_`k''
        }
    }
    return scalar K            = `K'
    return scalar N            = `Nest'
    return scalar ntreat       = `ntreat'
    return scalar anticipation = `anticipation'
    return scalar sigcrit      = `sigc'
    return scalar adjgap       = `adjgap'
    return scalar adjk         = `adjk'
    return local mediator "`mediator'"
    return local wtype   "`weight'"
    return local wexp    `"`exp'"'
    return local adjust  "`adjust'"
    return local version "`version'"
    return local cmd     "med2s"
end
