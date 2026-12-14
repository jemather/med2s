*! _med2s_wcheck 1.1.0  2026-12-14  med2s package
*  1.1.0  new. The weight rules shared by med2s and med2s_diag: gen(newvar)
*         holds the weight on the touse rows; rows with a missing weight
*         leave touse; negative weights are an error (402); weights must be
*         constant within each unit (459); weight-0 rows leave touse; an
*         empty sample is an error (2000).
program define _med2s_wcheck, sortpreserve
    syntax , TOUSE(varname) UNITvar(varname numeric) WEXP(string) GEN(name) CMD(string)
    qui gen double `gen' `wexp' if `touse'
    markout `touse' `gen'
    qui count if `touse' & `gen' < 0
    if (r(N) > 0) {
        display as error "`cmd': weights must be nonnegative"
        exit 402
    }
    tempvar wlo whi
    qui by `unitvar', sort: egen double `wlo' = min(cond(`touse', `gen', .))
    qui by `unitvar': egen double `whi' = max(cond(`touse', `gen', .))
    qui count if `touse' & `wlo' != `whi'
    if (r(N) > 0) {
        display as error "`cmd': weights must be constant within each unit (`unitvar'):"
        display as error "  `=r(N)' row(s) belong to units whose weight varies. Use a fixed weight per"
        display as error "  unit, such as its pre-period or base-year value: a weight that moves with"
        display as error "  treatment would make the weighting itself an outcome of treatment."
        exit 459
    }
    qui replace `touse' = 0 if `gen' == 0
    qui count if `touse'
    if (r(N) == 0) {
        display as error "`cmd': no observations with positive weight"
        exit 2000
    }
end
