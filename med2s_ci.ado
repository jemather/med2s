*! med2s_ci 1.1.0  2026-12-14  med2s package
*  1.1.0  [pweight|aweight] (see med2s): passed to the point estimate and to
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
    syntax [if] [in] [pweight aweight], OUTcome(varname numeric) MEDiator(varname numeric) ///
        ABSorb(varlist numeric) TREATment(varname) CLUSTER(varname) ///
        [X(varlist numeric) VERSION(string) BPATH(string) UNITvar(varname numeric) ///
         TIMEvar(varname numeric) ADJUST(string) ADJGAP(integer 1) ADJK(integer 3) ///
         MINSIGNAL(real 0) SIGCRIT(string) COVars(varlist fv) COVARSM(varlist fv) ///
         REPS(integer 1000) SEED(integer 0) LEVel(real 95) DOTS(integer 10) ///
         SAVing(string asis) NOLEAN ANTicipation(integer 0) KEEPSINGletons]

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
    local pe_lowsignal = r(lowsignal)
    local pe_sshare_ret = r(sshare)
    foreach s in sig_d sig_se sig_t sig_F sig_G {
        local pe_`s' = r(`s')
    }
    if ("`adjust'" == "placebo") local statlist `statlist' lowsignal=r(lowsignal)

    if (`seed' != 0) set seed `seed'
    display as txt _n "running `reps' cluster-bootstrap reps (adjust: `adjust')..."
    preserve
        qui keep if `touse'
        display as txt "  (one dot per `dots' reps; `reps' reps total)"
        * draws stored as double via saving(, double); simulate's default
        * in-memory storage is float
        tempfile simdraws
        simulate `statlist', reps(`reps') dots(`dots') nolegend ///
            saving(`simdraws', double): ///
            med2s_bs `wpass', outcome(`outcome') mediator(`mediator') ///
            absorb(`absorb') treatment(`treatment') cluster(`cluster') `passopts' `nolean'
        qui use `simdraws', clear

        local lo = (100 - `level')/2
        local hi = 100 - `lo'
        qui count if !missing(total)
        local nvalid = r(N)

        display as txt _n "{hline 84}"
        display as txt "med2s 1.1.0 -- cluster bootstrap (`nvalid' of `reps' reps ran, `level'% percentile CI, adjust `adjust')"
        if ("`weight'" != "") display as txt "weights: [`weight' `exp'], constant within unit"
        display as txt "{hline 84}"
        display as txt %-28s "quantity" %11s "estimate" %11s "boot SE" %11s "CI low" %11s "CI high" %7s "valid"
        foreach s of local stats {
            _med2s_ci_row `s', pe(`pe_`s'') lo(`lo') hi(`hi') adjust(`adjust')
            return scalar `s'     = `pe_`s''
            return scalar `s'_bse = r(bse)
            return scalar `s'_lo  = r(lo)
            return scalar `s'_hi  = r(hi)
        }
        display as txt "{hline 84}"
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
            display as txt %-28s "signal d = v1 - v0" as res %11.4f `pe_sig_d' %11.4f `d_bse' ///
                %11.4f `d_lo' %11.4f `d_hi' %7.0f `d_nv'
            display as txt "  analytic: se " as res %9.4f `pe_sig_se' as txt "  t_d " as res %6.2f `pe_sig_t' ///
                as txt "  F_d " as res %8.2f `pe_sig_F' as txt "   analytic/bootstrap SE " as res %6.3f `se_ratio'
            if (`sigc' < .) {
                display as txt "  one-sided bootstrap bound for d (" as res %4.1f 100*normal(-`sigc') ///
                    as txt " pctile) " as res %9.4f `d_lo1s' as txt ": " ///
                    cond(`boot_low' == 1, "LOW SIGNAL", cond(`boot_low' == 0, "ok", "n/a"))
            }
            display as txt "{hline 84}"
            qui summarize lowsignal
            display as txt "Low-signal flag (t_d < " cond(`sigc' < ., "`sigc'", "off") ///
                cond(`minsignal' > 0, " or share < `minsignal'", "") ", or undefined) in " ///
                as res %4.1f 100*r(mean) ///
                as txt "% of reps (point estimate: " cond(`pe_lowsignal', "LOW SIGNAL", "ok") ")."
            if (`pe_sig_G' < 100 & `sigc' < .) {
                display as txt "Only " as res `pe_sig_G' as txt " clusters: the analytic t_d flag is liberal below ~700 clusters"
                display as txt "(false pass ~6% at 136, ~10% at 34); below ~100 read the bootstrap bound above"
                display as txt "(itself ~8% at 34 clusters)."
            }
            display as txt "The flag is a label: the intervals above are unconditional."
            display as txt "Adjusted quantities have no naive SE; these bootstrap intervals are the inference."
        }
        else {
            display as error "adjust(none): the unadjusted within b-path is diluted by the mediator's ordinary"
            display as error "variation; these intervals cover that biased quantity."
        }
        display as txt "Cluster bootstrap over `cluster', re-running every first stage per rep."
        display as txt "Cluster at the level treatment is assigned, or the intervals are too narrow."
        display as txt "{hline 84}"
        return scalar nvalid = `nvalid'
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
            display as txt `"bootstrap draws saved to `savefile'"'
        }
    restore
end

program define _med2s_ci_row, rclass
    syntax name, PE(string) LO(real) HI(real) ADJUST(string)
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
    local adjlab "adjusted"
    if ("`adjust'" != "placebo") local adjlab "UNADJUSTED"
    local nm "`s'"
    if ("`s'" == "total")         local nm "total"
    if ("`s'" == "a")             local nm "a-path"
    if ("`s'" == "b_dev")         local nm "b-path (within, `adjlab')"
    if ("`s'" == "dev_nde")       local nm "NDE (direct)"
    if ("`s'" == "dev_nie")       local nm "NIE (indirect)"
    if ("`s'" == "b_dev_unadj")   local nm "  b-path unadjusted"
    if ("`s'" == "dev_nie_unadj") local nm "  NIE unadjusted"
    if ("`s'" == "sshare")        local nm "  signal share"
    if ("`s'" == "b_lev")         local nm "b-path levels (cmp)"
    if ("`s'" == "lev_nde")       local nm "levels NDE (cmp)"
    if ("`s'" == "lev_nie")       local nm "levels NIE (cmp)"
    display as txt %-28s "`nm'" as res %11.4f `pe' %11.4f `bse' %11.4f `cl' %11.4f `ch' %7.0f `nv'
    return scalar bse = `bse'
    return scalar lo  = `cl'
    return scalar hi  = `ch'
end
