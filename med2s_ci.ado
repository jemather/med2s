*! med2s_ci 1.1.0  2026-12-28  med2s package
*  1.1.0  (2026-12-28, branch multimed) mediator() takes a varlist. With one
*         variable nothing changes; with two or more, med2s_ci hands the call
*         to _med2s_multi_ci.
*  1.1.0  (2026-12-16) Own replication loop instead of simulate: identical draws (same
*         seed, same order), but simulate printed "x" / "Error occurred" for
*         every rep with any missing statistic, including the expected reps
*         whose b-path is undefined (d = v1 - v0 <= 0). Now x marks only a
*         rep where med2s failed; draws carry rc (med2s's return code, 0 =
*         ran). Compact display: one table (Total, NIE, NDE, a, b, signal d)
*         with a valid-reps column, and one-line notes: undefined reps,
*         failed reps (with codes), not identified. New r(nfail), r(nundef).
*         Draws are stamped med2s_rev "1.1.0". Estimates and CIs unchanged.
*  1.1.0  (2026-12-14) [pweight|aweight] (see med2s): passed to the point estimate and to
*         every replicate; draws record _dta[med2s_wtype], _dta[med2s_wexp].
*         Draws files are stamped med2s_rev "1.1.0". Fix: a quoted saving()
*         filename (needed for paths with spaces) failed with r(111) after
*         the reps had run (the test of the file name lacked compound quotes).
*  1.0.0  first public release. keepsingletons passed through (singletons
*         are dropped by default; see med2s); draws record it in
*         _dta[med2s_singletons]. Draws files are stamped med2s_rev "1.0.0".
*  dev 4.1.1  string cluster ids: cluster() marked out with strok.
*  Point estimates + cluster-bootstrap SEs and percentile CIs. Every rep
*  re-runs the whole pipeline (med2s_bs). Unchanged from med2s.do r3.8 except
*  for the 4.0 defaults (adjust(placebo), version(dev)), the removal of
*  bpath()/cohort/trim(), and a small-cluster note on the signal flag.
*    med2s_ci, outcome(Y) mediator(M) absorb(unit year) treatment(D) ///
*        cluster(assignment-level id) [adjust(placebo|none) adjgap(1) adjk(3)
*        anticipation(0) sigcrit(1.645) minsignal(0) x() covars() covarsm()
*        version(dev|levels|both) reps(1000) seed() level(95) dots(10)
*        saving(file[, replace]) nolean]
program define med2s_ci, rclass
    local cmdline `"`0'"'
    syntax [if] [in] [pweight aweight], OUTcome(varname numeric) MEDiator(varlist numeric) ///
        ABSorb(varlist numeric) TREATment(varname) CLUSTER(varname) ///
        [X(varlist numeric) VERSION(string) BPATH(string) UNITvar(varname numeric) ///
         TIMEvar(varname numeric) ADJUST(string) ADJGAP(integer 1) ADJK(integer 3) ///
         MINSIGNAL(real 0) SIGCRIT(string) COVars(varlist fv) COVARSM(varlist fv) ///
         REPS(integer 1000) SEED(integer 0) LEVel(real 95) DOTS(integer 10) ///
         SAVing(string asis) NOLEAN ANTicipation(integer 0) KEEPSINGletons]

    if (`: word count `mediator'' > 1) {
        _med2s_multi_ci `cmdline'
        return add
        exit
    }
    * keep the weight: the syntax call that parses saving() resets them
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

    if (!inlist(lower("`bpath'"), "", "within")) {
        display as error "bpath() was removed: the b-path is always within-unit."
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
    local tvopt ""
    if ("`timevar'" != "") local tvopt timevar(`timevar')
    local uvopt ""
    if ("`unitvar'" != "") local uvopt unitvar(`unitvar')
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

    local stats total a b_dev dev_nde dev_nie
    if ("`adjust'" == "placebo")               local stats `stats' b_dev_unadj dev_nie_unadj sshare
    local momstats ""
    if ("`adjust'" == "placebo")               local momstats mom_c1 mom_v1 mom_c0 mom_v0
    if (inlist("`version'", "levels", "both")) local stats `stats' b_lev lev_nde lev_nie
    local statlist ""
    foreach s of local stats {
        local pe_`s' = r(`s')
        local statlist `statlist' `s'=r(`s')
    }
    foreach s of local momstats {
        local pe_`s' = r(`s')
        local statlist `statlist' `s'=r(`s')
    }
    local Nobs = r(N)
    local pe_lowsignal = r(lowsignal)
    local pe_sshare_ret = r(sshare)
    foreach s in sig_d sig_se sig_t sig_F sig_G {
        local pe_`s' = r(`s')
    }
    if ("`adjust'" == "placebo") local statlist `statlist' lowsignal=r(lowsignal)

    local dnames `stats' `momstats'
    if ("`adjust'" == "placebo") local dnames `dnames' lowsignal
    _med2s_nlev `cluster' if `touse'
    local ncl = r(n)

    if (`seed' != 0) set seed `seed'
    preserve
        qui keep if `touse'
        *-> 1.1.0: our own replication loop (was simulate). Same draws: one
        *   med2s_bs call per rep, in order, nothing else touching the RNG.
        *   rc = med2s's return code in the rep (0 = ran); a rep that ran can
        *   still have b undefined (v1 <= v0), which is not a failure.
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
            qui count if rc == 0 & missing(b_dev)
            local nund = r(N)
        }

        foreach s of local stats {
            _med2s_ci_stat `s', lo(`lo') hi(`hi')
            local bse_`s' = r(bse)
            local lo_`s'  = r(lo)
            local hi_`s'  = r(hi)
            local nv_`s'  = r(nv)
            return scalar `s'     = `pe_`s''
            return scalar `s'_bse = `bse_`s''
            return scalar `s'_lo  = `lo_`s''
            return scalar `s'_hi  = `hi_`s''
        }
        local d_bse = .
        local d_lo  = .
        local d_hi  = .
        local d_lo1s = .
        local d_nv  = 0
        local boot_low = .
        local se_ratio = .
        if ("`adjust'" == "placebo") {
            *-> signal test: bootstrap distribution of d = v1 - v0
            tempvar db
            qui gen double `db' = mom_v1 - mom_v0
            qui count if !missing(`db')
            local d_nv = r(N)
            if (`d_nv' > 1) {
                qui summarize `db'
                local d_bse = r(sd)
                _pctile `db', p(`lo' `hi')
                local d_lo = r(r1)
                local d_hi = r(r2)
                if (`sigc' < .) {
                    local p1s = 100*normal(-`sigc')
                    if (`p1s' > 0 & `p1s' < 100) {
                        _pctile `db', p(`p1s')
                        local d_lo1s = r(r1)
                        local boot_low = (`d_lo1s' <= 0)
                    }
                }
                if (`pe_sig_se' < . & `d_bse' < . & `d_bse' > 0) local se_ratio = `pe_sig_se'/`d_bse'
            }
        }

        *-> 1.1.0: compact display
        local vlev = inlist("`version'", "levels", "both")
        display as txt _n "Mediation, cluster bootstrap" _col(49) "Number of obs" _col(67) "= " as res %10.0fc `Nobs'
        display as txt "Outcome:   " as res abbrev("`outcome'", 32) as txt _col(49) "Clusters" _col(67) "= " as res %10.0fc `ncl'
        display as txt "Mediator:  " as res abbrev("`mediator'", 32) as txt _col(49) "Replications" _col(67) "= " as res %10.0fc `reps'
        if ("`weight'" != "") display as txt "Treatment: " as res abbrev("`treatment'", 32) as txt _col(49) "Weights" _col(67) "= " as res %10s "`weight'"
        else display as txt "Treatment: " as res abbrev("`treatment'", 32)
        display as txt "{hline 13}{c TT}{hline 64}"
        local cih "[`level'% percentile CI]"
        display as txt _col(14) "{c |}" _col(18) "Estimate" _col(30) "Boot SE" _col(`=37 + floor((22 - udstrlen("`cih'"))/2)') "`cih'" _col(60) "Valid reps"
        display as txt "{hline 13}{c +}{hline 64}"
        local i = 0
        foreach s in total dev_nie dev_nde a b_dev b_lev lev_nie lev_nde {
            local inlist : list posof "`s'" in stats
            if (!`inlist') continue
            if ("`s'" == "b_lev") display as txt "{hline 13}{c +}{hline 64}"
            local nm = cond("`s'" == "total", "Total", cond("`s'" == "dev_nie", "NIE", ///
                cond("`s'" == "dev_nde", "NDE", cond("`s'" == "a", "a-path", ///
                cond("`s'" == "b_dev", "b-path", cond("`s'" == "b_lev", "b levels", ///
                cond("`s'" == "lev_nie", "NIE levels", "NDE levels")))))))
            _med2s_trow "`nm'" `pe_`s'' `bse_`s'' `lo_`s'' `hi_`s'', n(`nv_`s'')
        }
        if ("`adjust'" == "placebo") {
            display as txt "{hline 13}{c +}{hline 64}"
            _med2s_trow "signal d" `pe_sig_d' `d_bse' `d_lo' `d_hi', n(`d_nv')
        }
        display as txt "{hline 13}{c BT}{hline 64}"
        if ("`adjust'" == "placebo") {
            display as txt "Placebo-adjusted b (gap `adjgap', k `adjk'). t_d = " as res strtrim(string(`pe_sig_t', "%4.2f")) _c
            if (`sigc' < .) display as txt "; " strtrim(string(100*normal(-`sigc'), "%4.0f")) "% bootstrap bound for d = " ///
                as res strtrim(string(`d_lo1s', "%9.3g")) as txt "."
            else display as txt "."
            if (`pe_lowsignal' == 1) {
                display as error "b-path not identified at the point estimate (t_d < `sigc' or d <= 0)."
            }
            else if (`boot_low' == 1 & `pe_sig_G' < 100) {
                display as error "Bootstrap bound for d <= 0 with < 100 clusters: b-path not identified."
            }
            if (`nund' > 0) {
                display as txt "b, NIE, NDE undefined (d <= 0) in " as res `nund' as txt " of " as res `reps' ///
                    as txt " reps; CIs use the other " as res `reps' - `nund' - `nfail' as txt "."
            }
        }
        else {
            display as error "adjust(none): b-path biased toward the mediator's ordinary variation."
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
        return scalar lowsignal = `pe_lowsignal'
        return scalar sshare_pe = `pe_sshare_ret'
        return scalar sigcrit = `sigc'
        return scalar minsignal = `minsignal'
        foreach s in sig_d sig_se sig_t sig_F sig_G {
            return scalar `s' = `pe_`s''
        }
        return scalar d_bse = `d_bse'
        return scalar d_lo  = `d_lo'
        return scalar d_hi  = `d_hi'
        return scalar d_lo1s = `d_lo1s'
        return scalar d_nv  = `d_nv'
        return scalar boot_lowsignal = `boot_low'
        return scalar se_ratio = `se_ratio'
        foreach s of local stats {
            qui count if !missing(`s')
            return scalar `s'_nv = r(N)
        }
        if (`"`savefile'"' != "") {
            capture drop `db'
            qui gen long rep = _n
            foreach s in `stats' `momstats' lowsignal {
                qui gen double pe_`s' = `pe_`s''
            }
            if ("`adjust'" == "placebo") {
                foreach s in sig_d sig_se sig_t sig_G {
                    qui gen double pe_`s' = `pe_`s''
                }
            }
            char _dta[med2s_rev]    "1.1.0"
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
            char _dta[med2s_minsignal] "`minsignal'"
            char _dta[med2s_sigcrit]   "`sigc'"
            char _dta[med2s_anticipation] "`anticipation'"
            local leanchar lean
            if ("`nolean'" != "") local leanchar nolean
            char _dta[med2s_lean]      "`leanchar'"
            local skchar drop
            if ("`keepsingletons'" != "") local skchar keep
            char _dta[med2s_singletons] "`skchar'"
            char _dta[med2s_call]   "outcome(`outcome') mediator(`mediator') absorb(`absorb') treatment(`treatment') cluster(`cluster') adjust(`adjust') adjgap(`adjgap') adjk(`adjk') anticipation(`anticipation') minsignal(`minsignal') sigcrit(`sigc') version(`version')"
            qui save `savefile', `savereplace'
            display as txt `"Draws saved to `savefile'."'
        }
    restore
end

program define _med2s_ci_stat, rclass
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
