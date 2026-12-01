*! _med2s_pmom 1.0.0  2026-11-30  med2s package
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
        LEAN NOSE GENRM(name)]

    marksample touse, novarlist
    markout `touse' `uy' `um' `x'
    local nx : word count `x'
    qui count if `touse'
    local n = r(N)

    tempvar ry rm pyy pmm
    if ("`x'" == "" & "`lean'" != "") {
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
    qui gen double `pyy' = `ry'*`rm' if `touse'
    qui gen double `pmm' = `rm'^2 if `touse'
    qui summarize `pyy' if `touse', meanonly
    local sxy = r(sum)
    qui summarize `pmm' if `touse', meanonly
    local sxx = r(sum)
    local dfr = `n' - `q'

    local slope = .
    local cov = .
    local var = .
    local se = .
    if (`dfr' > 0 & `sxx' > 0) {
        local slope = `sxy'/`sxx'
        local cov = `sxy'/`dfr'
        local var = `sxx'/`dfr'
        if ("`nose'" == "") {
            if ("`cluster'" != "") capture qui reg `ry' `rm' if `touse', nocons vce(cluster `cluster')
            else                   capture qui reg `ry' `rm' if `touse', nocons
            if (!_rc) local se = _se[`rm']
        }
    }
    return scalar slope = `slope'
    return scalar cov   = `cov'
    return scalar var   = `var'
    return scalar se    = `se'
    return scalar n     = `n'
    return scalar q     = `q'
end
