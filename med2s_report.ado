*! med2s_report 1.0.0  2026-11-30  med2s package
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

    * display
    display as txt _n "{hline 128}"
    display as txt "med2s_report 1.0.0: `lev1'% percentile CIs; breakdown share at pi = `pi'" _c
    if (`pi' == 0) display as txt " (conservative)"
    else display as txt " (assumes a non-transmitting share of the mediator response)"
    display as txt "{hline 128}"
    display as txt %-31s "mediator" %-25s "total" %-25s "NIE" %-25s "NDE" %7s "t_d" %7s "signal" %8s "brkdown"
    forvalues i = 1/`nf' {
        local ci_tot = strtrim(string(`T'[`i',1], "%9.3f")) + " [" + strtrim(string(`T'[`i',2], "%9.3f")) + ", " + strtrim(string(`T'[`i',3], "%9.3f")) + "]"
        if (`T'[`i',12] == 1 | "`force'" != "") {
            local ci_nie = strtrim(string(`T'[`i',4], "%9.3f")) + " [" + strtrim(string(`T'[`i',5], "%9.3f")) + ", " + strtrim(string(`T'[`i',6], "%9.3f")) + "]"
            local ci_nde = strtrim(string(`T'[`i',7], "%9.3f")) + " [" + strtrim(string(`T'[`i',8], "%9.3f")) + ", " + strtrim(string(`T'[`i',9], "%9.3f")) + "]"
            local bds = strtrim(string(`T'[`i',11], "%9.2f"))
        }
        else {
            local ci_nie "not identified"
            local ci_nde "--"
            local bds "--"
        }
        local shs = strtrim(string(`T'[`i',10], "%9.2f"))
        local tds = strtrim(string(`T'[`i',13], "%9.1f"))
        local labshort = substr(`"`lab`i''"', 1, 30)
        display as txt %-31s `"`labshort'"' as res %-25s "`ci_tot'" %-25s "`ci_nie'" %-25s "`ci_nde'" %7s "`tds'" %7s "`shs'" %8s "`bds'"
        local rlab`i' `"`lab`i''"'
        local rtot`i' `"`ci_tot'"'
        local rnie`i' `"`ci_nie'"'
        local rnde`i' `"`ci_nde'"'
    }
    display as txt "{hline 128}"
    display as txt "t_d: signal test of treatment-induced mediator variance; a flagged point estimate is reported as not"
    display as txt "identified. signal: share 1 - v0/v1 (a fragility descriptive). Breakdown share: share of the treatment-"
    display as txt "induced mediator-outcome covariance that treatment-induced confounding must explain for the NIE CI to include 0."
    display as txt "Total is identical across mediators estimated on the same sample."
    display as txt "{hline 128}"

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
        forvalues i = 1/`nf' {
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
        display as txt "table exported to `expfile'"
    }
    return scalar pi = `pi'
    return scalar level = `lev1'
    return matrix table = `T'
end
