*! _med2s_multi_ci 1.1.0  2026-12-28  med2s package
*  1.1.0  (2026-12-28, review) Mediators: header abbreviated to fit; with
*         sigcrit(off) the notes no longer print "t < .".
*  1.1.0  (2026-12-28, branch multimed) new. med2s_ci with two or more
*         mediators, called by med2s_ci when mediator() names more than one
*         variable (with one, med2s_ci runs its own code, unchanged). Ported
*         from med2s-py's med2s_multi_ci (prototype).
*  Every rep re-runs the whole pipeline (med2s_bs: bsample by cluster, each
*  resampled copy of a unit its own unit and cluster id, as for one mediator).
*  A rep whose S1 - S0 is not positive definite has no b: it is counted
*  (r(nundef)) and left out of the b and NIE intervals, as med2s_ci leaves
*  out reps with d <= 0. Percentile intervals for Total, NIE, NDE and each
*  mediator's a, b and NIE.
*  RETURNS: for s in total dev_nie dev_nde a_k b_dev_k dev_nie_k: s, s_bse,
*  s_lo, s_hi, s_nv; the point estimate's flags (lowsignal, pd, sig_lam,
*  sig_lam_se, sig_lam_t, sig_G, lowsignal_k, sig_t_k); nvalid nfail nundef K.
*  saving(): one row per rep, the statistics above plus the moments
*  (c1_k c0_k S1_jl S0_jl), rc, rep, pe_* point values (with each mediator's
*  pe_sig_t_k and pe_sshare_k, for med2s_report), and _dta[] chars.
program define _med2s_multi_ci, rclass
    syntax [if] [in] [pweight aweight], OUTcome(varname numeric) MEDiator(varlist numeric) ///
        ABSorb(varlist numeric) TREATment(varname) CLUSTER(varname) ///
        [X(varlist numeric) VERSION(string) BPATH(string) UNITvar(varname numeric) ///
         TIMEvar(varname numeric) ADJUST(string) ADJGAP(integer 1) ADJK(integer 3) ///
         MINSIGNAL(real 0) SIGCRIT(string) COVars(varlist fv) COVARSM(varlist fv) ///
         REPS(integer 1000) SEED(integer 0) LEVel(real 95) DOTS(integer 10) ///
         SAVing(string asis) NOLEAN ANTicipation(integer 0) KEEPSINGletons]

    local weight_ `"`weight'"'
    local exp_ `"`exp'"'
    _med2s_parsesig `"`sigcrit'"'
    local sigc = r(c)
    local savefile ""
    local savereplace ""
    if (`"`saving'"' != "") {
        local 0 `"`saving'"'
        syntax anything(name=savefile id="filename") [, REPLACE]
        local savereplace `replace'
        if ("`savereplace'" == "") {
            capture confirm new file `savefile'
            if (_rc) {
                display as error `"saving(): file `savefile' already exists (use saving(`savefile', replace))"'
                exit 602
            }
        }
    }
    local weight `"`weight_'"'
    local exp `"`exp_'"'

    local K : word count `mediator'
    if (!inlist(lower("`bpath'"), "", "within")) {
        display as error "bpath() was removed: the b-path is always within-unit."
        exit 198
    }
    local adjust = lower("`adjust'")
    if ("`adjust'" == "") local adjust placebo
    local tvopt ""
    if ("`timevar'" != "") local tvopt timevar(`timevar')
    local uvopt ""
    if ("`unitvar'" != "") local uvopt unitvar(`unitvar')
    * version() and minsignal() are passed so med2s refuses them with K > 1
    local passopts x(`x') version(`version') `uvopt' `tvopt' ///
        adjust(`adjust') adjgap(`adjgap') adjk(`adjk') minsignal(`minsignal') ///
        sigcrit(`sigcrit') covars(`covars') covarsm(`covarsm') anticipation(`anticipation') `keepsingletons'

    tempvar touse
    mark `touse' `if' `in'
    markout `touse' `outcome' `mediator' `treatment' `absorb' `x'
    markout `touse' `cluster', strok
    local wpass ""
    if ("`weight'" != "") {
        tempvar wv
        qui gen double `wv' `exp'
        markout `touse' `wv'
        local wpass "[`weight'=`wv']"
    }

    med2s if `touse' `wpass', outcome(`outcome') mediator(`mediator') ///
        absorb(`absorb') treatment(`treatment') cluster(`cluster') `passopts' quietly

    local stats total dev_nie dev_nde
    forvalues k = 1/`K' {
        local stats `stats' a_`k' b_dev_`k' dev_nie_`k'
    }
    local flags lowsignal pd
    local moms ""
    forvalues k = 1/`K' {
        local flags `flags' lowsignal_`k'
    }
    forvalues j = 1/`K' {
        local moms `moms' c1_`j' c0_`j'
        forvalues l = `j'/`K' {
            local moms `moms' S1_`j'`l' S0_`j'`l'
        }
    }
    foreach s in `stats' `flags' {
        local pe_`s' = r(`s')
    }
    local pe_hasmom = 0
    capture confirm matrix r(S1)
    if (!_rc) {
        local pe_hasmom = 1
        tempname pS1 pS0 pc1 pc0
        foreach nm in S1 S0 c1 c0 {
            matrix `p`nm'' = r(`nm')
        }
    }
    forvalues j = 1/`K' {
        foreach nm in c1 c0 {
            local pe_`nm'_`j' = .
            if (`pe_hasmom') local pe_`nm'_`j' = `p`nm''[`j', 1]
        }
        forvalues l = `j'/`K' {
            foreach nm in S1 S0 {
                local pe_`nm'_`j'`l' = .
                if (`pe_hasmom') local pe_`nm'_`j'`l' = `p`nm''[`j', `l']
            }
        }
    }
    local Nobs = r(N)
    foreach s in sig_lam sig_lam_se sig_lam_t sig_G {
        local pe_`s' = r(`s')
    }
    forvalues k = 1/`K' {
        local pe_sig_t_`k' = r(sig_t_`k')
        local pe_sshare_`k' = r(sshare_`k')
    }
    local dnames `stats' `flags' `moms'
    _med2s_nlev `cluster' if `touse'
    local ncl = r(n)

    if (`seed' != 0) set seed `seed'
    preserve
        qui keep if `touse'
        tempname pf
        tempfile simdraws
        postfile `pf' double(`dnames') long rc using `simdraws'
        if (`dots' > 0) display as txt _n "Bootstrap replications (" as res `reps' ///
            as txt "; one dot per `dots', x = a failed rep)"
        local bad = 0
        local nmark = 0
        forvalues r = 1/`reps' {
            capture quietly med2s_bs `wpass', outcome(`outcome') mediator(`mediator') ///
                absorb(`absorb') treatment(`treatment') cluster(`cluster') `passopts' `nolean'
            local rc = _rc
            if (`rc' == 1) error 1
            if (`rc' == 0) local rc = r(rc)
            local post ""
            foreach s of local dnames {
                if (`rc' == 0) local post `post' (r(`s'))
                else           local post `post' (.)
            }
            post `pf' `post' (`rc')
            if (`dots' > 0) {
                if (`rc' != 0) local bad = 1
                if (mod(`r', `dots') == 0 | `r' == `reps') {
                    if (`bad') display as error "x" _c
                    else       display as txt "." _c
                    local bad = 0
                    local ++nmark
                    if (mod(`nmark', 50) == 0 & `r' < `reps') display as txt %7.0f `r'
                }
            }
        }
        if (`dots' > 0) display ""
        postclose `pf'
        qui use `simdraws', clear

        local lo = (100 - `level')/2
        local hi = 100 - `lo'
        qui count if !missing(total)
        local nvalid = r(N)
        qui count if rc != 0
        local nfail = r(N)
        local nund = 0
        if ("`adjust'" == "placebo") {
            qui count if rc == 0 & pd != 1
            local nund = r(N)
        }
        foreach s of local stats {
            _med2s_mci_stat `s', lo(`lo') hi(`hi')
            local bse_`s' = r(bse)
            local lo_`s'  = r(lo)
            local hi_`s'  = r(hi)
            local nv_`s'  = r(nv)
            return scalar `s'     = `pe_`s''
            return scalar `s'_bse = `bse_`s''
            return scalar `s'_lo  = `lo_`s''
            return scalar `s'_hi  = `hi_`s''
            return scalar `s'_nv  = `nv_`s''
        }

        *-> display
        display as txt _n "Mediation, cluster bootstrap, `K' mediators" _col(49) "Number of obs" _col(67) "= " as res %10.0fc `Nobs'
        display as txt "Outcome:   " as res abbrev("`outcome'", 32) as txt _col(49) "Clusters" _col(67) "= " as res %10.0fc `ncl'
        display as txt "Mediators: " as res cond(strlen("`mediator'") > 36, substr("`mediator'", 1, 33) + "...", "`mediator'") as txt _col(49) "Replications" _col(67) "= " as res %10.0fc `reps'
        if ("`weight'" != "") display as txt "Treatment: " as res abbrev("`treatment'", 32) as txt _col(49) "Weights" _col(67) "= " as res %10s "`weight'"
        else display as txt "Treatment: " as res abbrev("`treatment'", 32)
        display as txt "{hline 13}{c TT}{hline 64}"
        local cih "[`level'% percentile CI]"
        display as txt _col(14) "{c |}" _col(18) "Estimate" _col(30) "Boot SE" _col(`=37 + floor((22 - udstrlen("`cih'"))/2)') "`cih'" _col(60) "Valid reps"
        display as txt "{hline 13}{c +}{hline 64}"
        _med2s_trow "Total" `pe_total' `bse_total' `lo_total' `hi_total', n(`nv_total')
        _med2s_trow "NIE" `pe_dev_nie' `bse_dev_nie' `lo_dev_nie' `hi_dev_nie', n(`nv_dev_nie')
        _med2s_trow "NDE" `pe_dev_nde' `bse_dev_nde' `lo_dev_nde' `hi_dev_nde', n(`nv_dev_nde')
        forvalues k = 1/`K' {
            local m : word `k' of `mediator'
            display as txt "{hline 13}{c +}{hline 64}"
            display as res %-12s abbrev("`m'", 12) as txt " {c |}"
            foreach pr in "a-path a_`k'" "b-path b_dev_`k'" "NIE dev_nie_`k'" {
                gettoken lab s : pr
                local s = strtrim("`s'")
                _med2s_trow "`lab'" `pe_`s'' `bse_`s'' `lo_`s'' `hi_`s'', n(`nv_`s'')
            }
        }
        display as txt "{hline 13}{c BT}{hline 64}"
        if ("`adjust'" == "placebo") {
            display as txt "Joint placebo-adjusted b (gap `adjgap', k `adjk'). Joint t = " ///
                as res strtrim(string(`pe_sig_lam_t', "%4.2f")) as txt "."
            if (`pe_pd' != 1) display as error "b-path undefined at the point estimate: NIE and NDE are not identified."
            else if (`pe_lowsignal' == 1 & `sigc' < .) display as error "Joint NIE not identified at the point estimate (joint t < `sigc')."
            else if (`pe_lowsignal' == 1) display as error "Joint NIE not identified at the point estimate (a signal share is undefined)."
            else {
                local lowk ""
                forvalues k = 1/`K' {
                    if (`pe_lowsignal_`k'') local lowk `lowk' `: word `k' of `mediator''
                }
                if ("`lowk'" != "" & `sigc' < .) display as error "Not identified separately (t < `sigc'):`lowk'. The joint NIE is."
                if ("`lowk'" != "" & `sigc' >= .) display as error "Not identified separately (signal share undefined):`lowk'. The joint NIE is."
            }
            if (`nund' > 0) {
                display as txt "b and NIE undefined (S1 - S0 not positive definite) in " as res `nund' as txt " of " as res `reps' ///
                    as txt " reps; their CIs use the other " as res `reps' - `nund' - `nfail' as txt "."
            }
        }
        else {
            display as error "adjust(none): b-path biased toward the mediators' ordinary variation."
        }
        if (`nfail' > 0) {
            qui levelsof rc if rc != 0, local(rcs)
            local rcl ""
            foreach c of local rcs {
                qui count if rc == `c'
                local rcl "`rcl' r(`c') x`r(N)'"
            }
            display as error "`nfail' rep(s) failed and were dropped:`rcl'."
        }
        return scalar nvalid = `nvalid'
        return scalar nfail  = `nfail'
        return scalar nundef = `nund'
        return scalar K      = `K'
        return scalar sigcrit = `sigc'
        foreach s in `flags' sig_lam sig_lam_se sig_lam_t sig_G {
            return scalar `s' = `pe_`s''
        }
        forvalues k = 1/`K' {
            return scalar sig_t_`k' = `pe_sig_t_`k''
        }
        return local mediator "`mediator'"
        if (`"`savefile'"' != "") {
            qui gen long rep = _n
            foreach s in `dnames' {
                qui gen double pe_`s' = `pe_`s''
            }
            foreach s in sig_lam sig_lam_se sig_lam_t sig_G {
                qui gen double pe_`s' = `pe_`s''
            }
            forvalues k = 1/`K' {
                qui gen double pe_sig_t_`k' = `pe_sig_t_`k''
                qui gen double pe_sshare_`k' = `pe_sshare_`k''
            }
            char _dta[med2s_rev]    "1.1.0"
            char _dta[med2s_K]      "`K'"
            char _dta[med2s_wtype]  "`weight'"
            char _dta[med2s_wexp]   `"`exp'"'
            char _dta[med2s_adjust] "`adjust'"
            char _dta[med2s_bpath]  "within"
            char _dta[med2s_reps]   "`reps'"
            char _dta[med2s_seed]   "`seed'"
            char _dta[med2s_level]  "`level'"
            char _dta[med2s_mediator]  "`mediator'"
            char _dta[med2s_outcome]   "`outcome'"
            char _dta[med2s_cluster]   "`cluster'"
            char _dta[med2s_sigcrit]   "`sigc'"
            char _dta[med2s_anticipation] "`anticipation'"
            local leanchar lean
            if ("`nolean'" != "") local leanchar nolean
            char _dta[med2s_lean]      "`leanchar'"
            local skchar drop
            if ("`keepsingletons'" != "") local skchar keep
            char _dta[med2s_singletons] "`skchar'"
            char _dta[med2s_call]   "outcome(`outcome') mediator(`mediator') absorb(`absorb') treatment(`treatment') cluster(`cluster') adjust(`adjust') adjgap(`adjgap') adjk(`adjk') anticipation(`anticipation') sigcrit(`sigc')"
            qui save `savefile', `savereplace'
            display as txt `"Draws saved to `savefile'."'
        }
    restore
end

* bootstrap SE (sd of the valid draws) and percentile interval of one statistic
* (as med2s_ci's _med2s_ci_stat, which is private to med2s_ci.ado)
program define _med2s_mci_stat, rclass
    syntax name, LO(real) HI(real)
    local s `namelist'
    qui count if !missing(`s')
    local nv = r(N)
    local bse = .
    local cl = .
    local ch = .
    if (`nv' > 1) {
        qui summarize `s'
        local bse = r(sd)
        _pctile `s', p(`lo' `hi')
        local cl = r(r1)
        local ch = r(r2)
    }
    return scalar bse = `bse'
    return scalar lo  = `cl'
    return scalar hi  = `ch'
    return scalar nv  = `nv'
end
