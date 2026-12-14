*! med2s_firststage 1.1.0  2026-12-14  med2s package
*  1.1.0  weights: [pweight|aweight] (treated alike). The untreated rows are
*         fitted by weighted least squares; rows with weight 0 are left out,
*         negative weights are an error. The screens are unchanged (they
*         depend only on which rows are present). Returns r(wtype), r(wexp).
*  1.0.0  identification screen: treated rows whose counterfactual the
*         untreated rows do not identify (unit and period in different
*         connected components of the untreated sample, or more generally a
*         fixed-effect row outside the untreated design's row space) are
*         dropped, with a warning, instead of being estimated under an
*         arbitrary normalization. Returns r(nunid). keepnoid skips it.
*         quietid (internal, used by med2s) suppresses the warning; the
*         caller reports the count.
*         Singleton screen (reghdfe convention): untreated rows whose level
*         in some absorb() dimension has exactly one untreated row are
*         dropped to a fixed point; treated rows that thereby lose their
*         untreated support are dropped by a second support pass. Returns
*         r(nsingle) and r(nsingle_tr). keepsingletons (or keepnoid) skips it.
*  dev 4.1.1  empty sample exits 2000 with a message (was r(3301) in Mata).
*  did2s first-stage residual for one variable: fit on untreated rows with the
*  absorb() fixed effects (and covars()), residual = variable minus fitted
*  counterfactual on every row. FE levels with no untreated support are
*  screened out first (iterated), exactly as did2s absorb() does.
*  Unchanged from med2s.do r3.8 except that the Mata is the package's own
*  vendored copy (med2s.mata) rather than did2s.ado's.
program define med2s_firststage, rclass
    syntax varname(numeric) [if] [in] [pweight aweight], ABSorb(varlist numeric) TREATment(varname) ///
        GEN(name) [COVars(varlist fv) SAMPLEvar(varname) ///
        TOLerance(real 1e-12) MAXITer(integer 2000) KEEPNOid KEEPSINGletons QUIETID]

    _med2s_mata
    capture confirm variable `gen'
    if !_rc {
        display as error "variable `gen' already exists -- drop it or pick another name"
        exit 110
    }

    tempvar touse
    mark `touse' `if' `in'
    if ("`samplevar'" != "") qui replace `touse' = 0 if !`samplevar'
    markout `touse' `varlist' `treatment' `absorb'

    if ("`covars'" != "") {
        fvrevar `covars', list
        markout `touse' `r(varlist)'
    }

    local wv ""
    if ("`weight'" != "") {
        tempvar wv
        qui gen double `wv' `exp' if `touse'
        markout `touse' `wv'
        qui count if `touse' & `wv' < 0
        if (r(N) > 0) {
            display as error "med2s_firststage: weights must be nonnegative"
            exit 402
        }
        qui replace `touse' = 0 if `wv' == 0
    }

    qui count if `touse'
    if (r(N) == 0) {
        display as error "med2s_firststage `varlist': no observations"
        exit 2000
    }

    tempvar noid
    qui gen byte `noid' = 0
    local ndrop = 0
    local iter  = 0
    local more  = 1
    while (`more' == 1 & `iter' < 20) {
        local ++iter
        mata: st_numscalar("__med2s_nid", _med2s_flag_nosupp("`absorb'", "`treatment'", "`touse'", "", "`noid'"))
        if (scalar(__med2s_nid) > 0 & "`keepnoid'" == "") {
            local ndrop = `ndrop' + scalar(__med2s_nid)
            qui replace `touse' = 0 if `noid'
        }
        else {
            local more = 0
        }
    }
    if (scalar(__med2s_nid) > 0 & "`keepnoid'" != "") {
        display as txt "warning: " scalar(__med2s_nid) " observation(s) have a fixed-effect level with no"
        display as txt "         untreated observations. {bf:keepnoid} keeps them; the first-stage"
        display as txt "         system is then inconsistent and the solver may not converge."
    }
    capture scalar drop __med2s_nid

    *-> singleton screen (1.0.0): peel untreated rows whose level in some
    *   absorb() dimension has one untreated row left, to a fixed point;
    *   treated rows that lose their untreated support go in a second
    *   support pass (counted separately as nsingle_tr)
    local nsingle = 0
    local nsingle_tr = 0
    if ("`keepsingletons'" == "" & "`keepnoid'" == "") {
        tempvar sing
        qui gen byte `sing' = 0
        mata: st_numscalar("__med2s_ns", _med2s_peel_single("`absorb'", "`treatment'", "`touse'", "`sing'"))
        local nsingle = scalar(__med2s_ns)
        capture scalar drop __med2s_ns
        if (`nsingle' > 0) {
            qui replace `touse' = 0 if `sing'
            local more = 1
            local it2 = 0
            while (`more' == 1 & `it2' < 20) {
                local ++it2
                mata: st_numscalar("__med2s_nid", _med2s_flag_nosupp("`absorb'", "`treatment'", "`touse'", "", "`noid'"))
                if (scalar(__med2s_nid) > 0) {
                    local nsingle_tr = `nsingle_tr' + scalar(__med2s_nid)
                    qui replace `touse' = 0 if `noid'
                }
                else local more = 0
            }
            capture scalar drop __med2s_nid
        }
        qui count if `touse'
        if (r(N) == 0) {
            display as error "med2s_firststage `varlist': no observations left after dropping singletons"
            exit 2000
        }
    }

    local Qvars ""
    if ("`covars'" != "") {
        fvrevar `covars' if `touse'
        local Qvars "`r(varlist)'"
    }

    *-> identification screen (1.0.0): drop treated rows whose counterfactual
    *   is not identified by the untreated rows
    local nunid = 0
    if ("`keepnoid'" == "") {
        qui count if `touse'
        if (r(N) > 0) {
            tempvar unid
            qui gen byte `unid' = 0
            mata: st_numscalar("__med2s_nunid", _med2s_flag_unid("`Qvars'", "`absorb'", "`treatment'", "`touse'", `tolerance', `maxiter', "`unid'"))
            local nunid = scalar(__med2s_nunid)
            capture scalar drop __med2s_nunid
            if (`nunid' > 0) {
                qui replace `touse' = 0 if `unid'
                if ("`quietid'" == "") {
                    display as txt "warning: `nunid' treated observation(s) of `varlist' dropped: their"
                    display as txt "         counterfactual is not identified by the untreated observations"
                    display as txt "         (fixed-effect levels in different connected components of the"
                    display as txt "         untreated sample). See {help med2s##identification:help med2s}."
                }
            }
        }
    }

    qui count if `touse'
    local nkept = r(N)
    if (`nkept' == 0) {
        display as error "no observations left after the identification screen"
        exit 2000
    }

    qui gen double `gen' = .
    mata: _med2s_fs("`varlist'", "`Qvars'", "`absorb'", "`treatment'", "`touse'", "`wv'", `tolerance', `maxiter', "`gen'")

    local ncovar : word count `Qvars'
    return scalar nkept  = `nkept'
    return scalar ndrop  = `ndrop'
    return scalar nunid  = `nunid'
    return scalar nsingle    = `nsingle'
    return scalar nsingle_tr = `nsingle_tr'
    return scalar niter  = `iter'
    return scalar ncovar = `ncovar'
    return scalar rmax   = scalar(__med2s_rmax)
    return local wtype "`weight'"
    return local wexp  `"`exp'"'
    capture scalar drop __med2s_rmax

    if (return(rmax) > `tolerance') {
        display as txt "warning: first-stage solver for `varlist' did not converge " ///
            "(max rel. residual " %8.1e return(rmax) ", tol `tolerance'). Interpret with caution."
    }
end
