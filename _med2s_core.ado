*! _med2s_core 1.1.0  2026-12-14  med2s package
*  1.1.0  wvar(): weighted means for total and a, weighted regressions
*         ([aw]) for the b-paths; total_se = sqrt(sum w^2 (u - mean)^2 /
*         (sum w)^2 * n/(n-1)), which is the 1.0.0 formula at w = 1.
*  1.0.0  first public release; no code change from dev 4.0 (2026-09-22).
*  Mediation combination on the estimation sample, given first-stage
*  residuals: total, the shared deviation a-path (and the raw levels contrast),
*  the UNADJUSTED within b-path, and optionally the levels b-path (comparison).
*  med2s replaces the b-path with the placebo-adjusted one under
*  adjust(placebo). Arithmetic identical to med2s.do r3.8's bpath(within)
*  branch; the fi/none specs and the diagnostic b-paths (b_none, b_between,
*  b_within_et, fi_slope, cohort) were removed in 4.0.
program define _med2s_core, rclass sortpreserve
    syntax [if], USEY(varname numeric) UMED(varname numeric) MEDLEV(varname numeric) ///
        TREATment(varname) UNITvar(varname numeric) [CLUSTER(varname) ///
        X(varlist numeric) VERSION(string) LEAN WVAR(varname numeric)]

    marksample touse, novarlist
    local islean = ("`lean'" != "")
    if ("`version'" == "") local version dev
    local vce ""
    if ("`cluster'" != "") local vce vce(cluster `cluster')

    local wt ""
    local wopt ""
    if ("`wvar'" != "") {
        local wt "[aw=`wvar']"
        local wopt "wvar(`wvar')"
    }

    tempvar tr
    qui gen byte `tr' = `touse' & `treatment'==1

    *-> total
    if ("`wvar'" == "") {
        qui summarize `usey' if `tr'
        local TOT    = r(mean)
        local VTOT   = r(Var)/r(N)
        local ntreat = r(N)
    }
    else {
        tempvar tw twy
        qui gen double `tw'  = `wvar' if `tr'
        qui gen double `twy' = `wvar'*`usey' if `tr'
        qui summarize `tw', meanonly
        local SW = r(sum)
        local ntreat = r(N)
        qui summarize `twy', meanonly
        local TOT = r(sum)/`SW'
        qui replace `twy' = (`tw'*(`usey' - `TOT'))^2 if `tr'
        qui summarize `twy', meanonly
        local VTOT = r(sum)/`SW'^2 * `ntreat'/(`ntreat' - 1)
    }

    *-> a-path (deviation, shared) and the raw levels contrast (diagnostic)
    if ("`x'" == "" & "`wvar'" != "") {
        qui summarize `umed' if `tr' `wt', meanonly
        local a1 = r(mean)
        qui summarize `umed' if `touse' & `treatment'==0 `wt', meanonly
        local a = `a1' - r(mean)
        qui summarize `medlev' if `tr' `wt', meanonly
        local l1 = r(mean)
        qui summarize `medlev' if `touse' & `treatment'==0 `wt', meanonly
        local araw = `l1' - r(mean)
    }
    else if ("`x'" == "") {
        qui summarize `umed' if `tr'
        local a1 = r(mean)
        qui summarize `umed' if `touse' & `treatment'==0
        local a = `a1' - r(mean)
        qui summarize `medlev' if `tr'
        local l1 = r(mean)
        qui summarize `medlev' if `touse' & `treatment'==0
        local araw = `l1' - r(mean)
    }
    else {
        qui reg `umed' `treatment' `x' if `touse' `wt'
        local a = _b[`treatment']
        qui reg `medlev' `treatment' `x' if `touse' `wt'
        local araw = _b[`treatment']
    }
    local comp = `araw' - `a'

    *-> unadjusted within b-path
    if (`islean' & "`x'" == "") {
        _med2s_pmom if `tr', uy(`usey') um(`umed') unitvar(`unitvar') lean nose `wopt'
        local bdev   = r(slope)
        local bdevse = .
    }
    else {
        qui areg `usey' `umed' `x' if `tr' `wt', absorb(`unitvar') `vce'
        local bdev   = _b[`umed']
        local bdevse = _se[`umed']
        if (`islean') local bdevse = .
    }

    *-> levels b-path (comparison; version levels/both only)
    local blev = .
    local blevse = .
    if ("`version'" != "dev") {
        if (!`islean' | "`wvar'" != "") {
            qui reg `usey' `medlev' `x' if `tr' `wt', `vce'
            local blev   = _b[`medlev']
            local blevse = _se[`medlev']
            if (`islean') local blevse = .
        }
        else if ("`x'" == "") {
            tempvar lyy lmm
            qui summarize `usey' if `tr', meanonly
            local ybar = r(mean)
            qui summarize `medlev' if `tr', meanonly
            local mbar = r(mean)
            qui gen double `lyy' = (`usey' - `ybar')*(`medlev' - `mbar') if `tr'
            qui gen double `lmm' = (`medlev' - `mbar')^2 if `tr'
            qui summarize `lyy' if `tr', meanonly
            local lsxy = r(sum)
            qui summarize `lmm' if `tr', meanonly
            if (r(sum) > 0) local blev = `lsxy'/r(sum)
        }
        else {
            qui reg `usey' `medlev' `x' if `tr'
            local blev = _b[`medlev']
        }
    }

    *-> decompositions
    local NIEd = `a' * `bdev'
    local NDEd = `TOT' - `NIEd'
    local NIEl = `a' * `blev'
    local NDEl = `TOT' - `NIEl'
    local NIEdse = abs(`a') * `bdevse'
    local NDEdse = sqrt(`VTOT' + `NIEdse'^2)
    local NIElse = abs(`a') * `blevse'
    local NDElse = sqrt(`VTOT' + `NIElse'^2)
    local TOTse  = sqrt(`VTOT')

    return scalar total       = `TOT'
    return scalar total_se    = `TOTse'
    return scalar a           = `a'
    return scalar a_raw       = `araw'
    return scalar composition = `comp'
    return scalar b_dev       = `bdev'
    return scalar b_dev_se    = `bdevse'
    return scalar b_lev       = `blev'
    return scalar b_lev_se    = `blevse'
    return scalar dev_nie     = `NIEd'
    return scalar dev_nde     = `NDEd'
    return scalar dev_nie_se  = `NIEdse'
    return scalar dev_nde_se  = `NDEdse'
    return scalar lev_nie     = `NIEl'
    return scalar lev_nde     = `NDEl'
    return scalar lev_nie_se  = `NIElse'
    return scalar lev_nde_se  = `NDElse'
    return scalar ntreat      = `ntreat'
end
