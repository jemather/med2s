*! med2s_report 1.1.0  2026-12-16  med2s package
*  1.1.0  (2026-12-16) compact display that fits 78 columns: estimates on one row, CIs
*         on the row below; weighted runs are starred (from the draws'
*         _dta[med2s_wtype]); the signal-share column left the display (still
*         in r(table) and the export). Export gains a weights column.
*  1.0.0  first public release; estimates unchanged from dev 4.0 (2026-09-22);
*         only the version shown in the output changed.
*  Results table across mediators, one row per med2s_ci draws file:
*  total [CI], NIE [CI], NDE [CI], t_d, signal share, breakdown share
*  (pi(#), default 0 = conservative). A point estimate flagged low-signal is
*  reported as "not identified" (force overrides). CIs are the percentile
*  intervals med2s_ci reports.
*    med2s_report file [file ...] [, labels("lab" ...) pi(#) level(#)
*                   export(file.csv[, replace]) force]
*  r(): matrix table (total total_lo total_hi nie nie_lo nie_hi nde nde_lo
*       nde_hi sshare breakdown identified t_d), one row per file.
*------------------------------------------------------------------------------
program define med2s_report, rclass
    syntax anything(name=files id="draws files") [, LABels(string asis) ///
        PI(real 0) LEVel(real -1) EXPort(string asis) FORCE]

    if (`pi' < 0 | `pi' >= 1) {
        display as error "med2s_report: pi() must be in [0, 1)"
        exit 198
    }
    local expfile ""
    local expreplace ""
    if (`"`export'"' != "") {
        local 0 `"`export'"'
        syntax anything(name=expfile id="export file") [, REPLACE]
        local expreplace `replace'
    }

    * split the file list and labels (quotes allowed)
    local nf = 0
    local rest `"`files'"'
    while (`"`rest'"' != "") {
        gettoken f rest : rest
        local ++nf
        local file`nf' `"`f'"'
    }
    local nl = 0
    local rest `"`labels'"'
    while (`"`rest'"' != "") {
        gettoken l rest : rest
        local ++nl
        local lab`nl' `"`l'"'
    }
    if (`nl' > 0 & `nl' != `nf') {
        display as error "med2s_report: `nl' labels for `nf' files"
        exit 198
    }

    tempname T
    preserve
    forvalues i = 1/`nf' {
        qui use `"`file`i''"', clear
        foreach v in total dev_nie dev_nde pe_total pe_dev_nie pe_dev_nde pe_mom_c1 {
            capture confirm numeric variable `v'
            if (_rc) {
                display as error "med2s_report: `file`i'' has no variable `v' (need med2s_ci ..., saving() with adjust(placebo))"
                exit 111
            }
        }
        if (`nl' == 0) {
            local lab`i' : char _dta[med2s_mediator]
            if (`"`lab`i''"' == "") local lab`i' `"`file`i''"'
        }
        local lv = `level'
        if (`lv' < 0) {
            local flev : char _dta[med2s_level]
            local lv = cond("`flev'" == "", 95, real("`flev'"))
        }
        if (`i' == 1) local lev1 = `lv'
        else if (`lv' != `lev1') {
            display as error "med2s_report: files use different CI levels (`lev1' vs `lv'); set level()"
            exit 198
        }
        local plo = (100 - `lv')/2
        local phi = 100 - `plo'

        local wt`i' : char _dta[med2s_wtype]
        local we`i' : char _dta[med2s_wexp]
        local ls = 0
        capture confirm numeric variable pe_lowsignal
        if (!_rc) local ls = (pe_lowsignal[1] == 1)
        local ssh = .
        capture confirm numeric variable pe_sshare
        if (!_rc) local ssh = pe_sshare[1]
        local tdv = .
        capture confirm numeric variable pe_sig_t
        if (!_rc) local tdv = pe_sig_t[1]
        local ident = (!`ls' & !missing(pe_dev_nie[1]))

        foreach q in total dev_nie dev_nde {
            local `q'_pe = pe_`q'[1]
            local `q'_lo = .
            local `q'_hi = .
            qui count if !missing(`q')
            if (r(N) > 1) {
                _pctile `q', p(`plo' `phi')
                local `q'_lo = r(r1)
                local `q'_hi = r(r2)
            }
        }
        local bd = .
        if (`ident' | "`force'" != "") {
            quietly _med2s_sens_core, src(`"`file`i''"') share(0) pi(`pi') level(`lv') `force'
            local bd = r(breakdown_share)
        }
        if (!`ident' & "`force'" == "") {
            foreach q in dev_nie dev_nde {
                local `q'_pe = .
                local `q'_lo = .
                local `q'_hi = .
            }
        }
        matrix `T' = nullmat(`T') \ (`total_pe', `total_lo', `total_hi', ///
            `dev_nie_pe', `dev_nie_lo', `dev_nie_hi', `dev_nde_pe', `dev_nde_lo', `dev_nde_hi', ///
            `ssh', `bd', `ident', `tdv')
    }
    restore
    matrix colnames `T' = total total_lo total_hi nie nie_lo nie_hi nde nde_lo nde_hi sshare breakdown identified t_d

    * display (1.1.0): estimate row, then CI row, 78 columns
    local anyw = 0
    display as txt _n "Mediation results (`lev1'% percentile CIs; breakdown share at pi = `pi')"
    display as txt "{hline 13}{c TT}{hline 64}"
    display as txt %-12s "Mediator" " {c |}" %16s "Total" %16s "NIE" %16s "NDE" %6s "t_d" %10s "Breakdown"
    display as txt "{hline 13}{c +}{hline 64}"
    forvalues i = 1/`nf' {
        local ident = (`T'[`i',12] == 1 | "`force'" != "")
        local e1 = strtrim(cond(abs(`T'[`i',1]) >= 100, string(`T'[`i',1], "%12.0fc"), string(`T'[`i',1], "%9.3f")))
        local c1 = "[" + strtrim(cond(abs(`T'[`i',2]) >= 100, string(`T'[`i',2], "%12.0fc"), string(`T'[`i',2], "%9.3f"))) + "," + strtrim(cond(abs(`T'[`i',3]) >= 100, string(`T'[`i',3], "%12.0fc"), string(`T'[`i',3], "%9.3f"))) + "]"
        if (`ident') {
            local e2 = strtrim(cond(abs(`T'[`i',4]) >= 100, string(`T'[`i',4], "%12.0fc"), string(`T'[`i',4], "%9.3f")))
            local e3 = strtrim(cond(abs(`T'[`i',7]) >= 100, string(`T'[`i',7], "%12.0fc"), string(`T'[`i',7], "%9.3f")))
            local c2 = "[" + strtrim(cond(abs(`T'[`i',5]) >= 100, string(`T'[`i',5], "%12.0fc"), string(`T'[`i',5], "%9.3f"))) + "," + strtrim(cond(abs(`T'[`i',6]) >= 100, string(`T'[`i',6], "%12.0fc"), string(`T'[`i',6], "%9.3f"))) + "]"
            local c3 = "[" + strtrim(cond(abs(`T'[`i',8]) >= 100, string(`T'[`i',8], "%12.0fc"), string(`T'[`i',8], "%9.3f"))) + "," + strtrim(cond(abs(`T'[`i',9]) >= 100, string(`T'[`i',9], "%12.0fc"), string(`T'[`i',9], "%9.3f"))) + "]"
            local bds = strtrim(string(`T'[`i',11], "%9.2f"))
        }
        else {
            local e2 "not ident."
            local e3 "--"
            local c2 ""
            local c3 ""
            local bds "--"
        }
        local tds = strtrim(string(`T'[`i',13], "%9.2f"))
        local star = cond("`wt`i''" != "", "*", "")
        if ("`star'" != "") local anyw = 1
        local labshort = abbrev(`"`lab`i''"', 11) + "`star'"
        display as txt %-12s `"`labshort'"' " {c |}" as res %16s "`e1'" %16s "`e2'" %16s "`e3'" %6s "`tds'" %10s "`bds'"
        display as txt %12s "" " {c |}" as res %16s "`c1'" %16s "`c2'" %16s "`c3'"
        local rlab`i' `"`lab`i''"'
        local rtot`i' `"`e1' `c1'"'
        local rnie`i' = cond(`ident', "`e2' `c2'", "not identified")
        local rnde`i' = cond(`ident', "`e3' `c3'", "--")
    }
    display as txt "{hline 13}{c BT}{hline 64}"
    if (`anyw') display as txt "* weighted run."

    if (`"`expfile'"' != "") {
        preserve
        qui clear
        qui set obs `nf'
        qui gen str80 mediator = ""
        foreach v in total nie nde {
            qui gen str40 `v'_ci = ""
        }
        qui gen double t_d = .
        qui gen double signal = .
        qui gen double breakdown = .
        foreach v in total total_lo total_hi nie nie_lo nie_hi nde nde_lo nde_hi {
            qui gen double `v' = .
        }
        qui gen byte identified = .
        qui gen str80 weights = ""
        forvalues i = 1/`nf' {
            if ("`wt`i''" != "") qui replace weights = `"[`wt`i'' `we`i'']"' in `i'
            qui replace mediator = `"`rlab`i''"' in `i'
            qui replace total_ci = `"`rtot`i''"' in `i'
            qui replace nie_ci   = `"`rnie`i''"' in `i'
            qui replace nde_ci   = `"`rnde`i''"' in `i'
            local j = 0
            foreach v in total total_lo total_hi nie nie_lo nie_hi nde nde_lo nde_hi {
                local ++j
                qui replace `v' = `T'[`i',`j'] in `i'
            }
            qui replace t_d        = `T'[`i',13] in `i'
            qui replace signal     = `T'[`i',10] in `i'
            qui replace breakdown  = `T'[`i',11] in `i'
            qui replace identified = `T'[`i',12] in `i'
        }
        qui export delimited using `expfile', `expreplace'
        restore
        display as txt "Table exported to `expfile'."
    }
    return scalar pi = `pi'
    return scalar level = `lev1'
    return matrix table = `T'
end
