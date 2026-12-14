*! _med2s_pmom 1.1.0  2026-12-14  med2s package
*  1.1.0  wvar(): weighted moments. Unit means are weighted means; sums carry
*         the weight; the divisor is df = sum(w) - sum over units of the
*         unit's mean weight - #x * mean(w), which is n - q at w = 1, is
*         invariant to rescaling w, and with integer weights equals the
*         unweighted df of the panel in which each unit is copied w times.
*         Returns r(df) (n - q when unweighted). lean is ignored with wvar().
*  1.0.0  first public release; no code change from dev 4.0 (2026-09-22).
*  Partialled second moments for the placebo-moment adjustment, WITHIN spec
*  (the only spec the package keeps): on the rows in `if', partial unit FE
*  (+ x) out of uy and um. Returns
*    slope = sum(ry*rm)/sum(rm^2)   (= the areg coefficient, by FWL)
*    cov = sum(ry*rm)/(n-q), var = sum(rm^2)/(n-q), q = units (+ #x)
*    se  = cluster-robust (cluster()) or OLS SE of the slope; nose skips it
*  genrm(newvar): keep the partialled mediator residual on the rows used.
*  Arithmetic identical to med2s.do r3.8's spec(within) branch.
program define _med2s_pmom, rclass sortpreserve
    syntax [if], UY(varname numeric) UM(varname numeric) ///
        UNITvar(varname numeric) [X(varlist numeric) CLUSTER(varname) ///
        LEAN NOSE GENRM(name) WVAR(varname numeric)]

    marksample touse, novarlist
    markout `touse' `uy' `um' `x' `wvar'
    if ("`wvar'" != "") local lean ""
    local nx : word count `x'
    qui count if `touse'
    local n = r(N)

    tempvar ry rm pyy pmm
    if ("`wvar'" != "") {
        tempvar sw swy swm
        qui by `unitvar', sort: egen double `sw' = total(cond(`touse', `wvar', .))
        qui by `unitvar': egen double `swy' = total(cond(`touse', `wvar'*`uy', .))
        qui by `unitvar': egen double `swm' = total(cond(`touse', `wvar'*`um', .))
        if ("`x'" == "") {
            qui gen double `ry' = `uy' - `swy'/`sw' if `touse'
            qui gen double `rm' = `um' - `swm'/`sw' if `touse'
        }
        else {
            qui areg `uy' `x' if `touse' [aw=`wvar'], absorb(`unitvar')
            qui predict double `ry' if `touse', residuals
            qui areg `um' `x' if `touse' [aw=`wvar'], absorb(`unitvar')
            qui predict double `rm' if `touse', residuals
        }
    }
    else if ("`x'" == "" & "`lean'" != "") {
        * lean: unit means by running sums (same arithmetic as egen mean)
        tempvar my mm nn
        sort `unitvar'
        qui by `unitvar': gen double `nn' = sum(`touse')
        qui by `unitvar': gen double `my' = sum(cond(`touse', `uy', .))
        qui by `unitvar': gen double `mm' = sum(cond(`touse', `um', .))
        qui by `unitvar': replace `my' = `my'[_N]/`nn'[_N]
        qui by `unitvar': replace `mm' = `mm'[_N]/`nn'[_N]
        qui gen double `ry' = `uy' - `my' if `touse'
        qui gen double `rm' = `um' - `mm' if `touse'
    }
    else if ("`x'" == "") {
        tempvar my mm
        qui by `unitvar', sort: egen double `my' = mean(cond(`touse', `uy', .))
        qui by `unitvar': egen double `mm' = mean(cond(`touse', `um', .))
        qui gen double `ry' = `uy' - `my' if `touse'
        qui gen double `rm' = `um' - `mm' if `touse'
    }
    else {
        qui areg `uy' `x' if `touse', absorb(`unitvar')
        qui predict double `ry' if `touse', residuals
        qui areg `um' `x' if `touse', absorb(`unitvar')
        qui predict double `rm' if `touse', residuals
    }
    tempvar ut
    if ("`lean'" != "") {
        sort `unitvar'
        qui by `unitvar': gen byte `ut' = `touse' & (sum(`touse') == 1)
    }
    else qui by `unitvar' `touse', sort: gen byte `ut' = (_n == 1) & `touse'
    qui count if `ut'
    local q = r(N) + `nx'

    if ("`genrm'" != "") qui gen double `genrm' = `rm' if `touse'
    local wmul ""
    if ("`wvar'" != "") local wmul "`wvar'*"
    qui gen double `pyy' = `wmul'`ry'*`rm' if `touse'
    qui gen double `pmm' = `wmul'`rm'^2 if `touse'
    qui summarize `pyy' if `touse', meanonly
    local sxy = r(sum)
    qui summarize `pmm' if `touse', meanonly
    local sxx = r(sum)
    local dfr = `n' - `q'
    local dfw = `dfr'
    if ("`wvar'" != "") {
        * df = sum(w) - sum_units mean_unit(w) - #x * mean(w)
        tempvar un uw
        qui summarize `wvar' if `touse', meanonly
        local W = r(sum)
        qui by `unitvar', sort: egen double `un' = total(`touse')
        qui gen double `uw' = `sw'/`un' if `ut'
        qui summarize `uw' if `ut', meanonly
        local dfw = `W' - r(sum) - `nx' * `W'/`n'
    }

    local slope = .
    local cov = .
    local var = .
    local se = .
    local wopt ""
    if ("`wvar'" != "") local wopt "[aw=`wvar']"
    if (`dfr' > 0 & `dfw' > 0 & `sxx' > 0) {
        local slope = `sxy'/`sxx'
        local cov = `sxy'/`dfw'
        local var = `sxx'/`dfw'
        if ("`nose'" == "") {
            if ("`cluster'" != "") capture qui reg `ry' `rm' if `touse' `wopt', nocons vce(cluster `cluster')
            else                   capture qui reg `ry' `rm' if `touse' `wopt', nocons
            if (!_rc) local se = _se[`rm']
        }
    }
    return scalar slope = `slope'
    return scalar cov   = `cov'
    return scalar var   = `var'
    return scalar se    = `se'
    return scalar n     = `n'
    return scalar q     = `q'
    return scalar df    = `dfw'
end
