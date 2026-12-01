*! _med2s_pseudotreat 1.0.0  2026-11-30  med2s package
*  1.0.0  first public release; no code change from dev 4.0 (2026-09-22).
*  gen = treatment, plus 1 on the untreated rows whose period index is
*  gap+1 .. gap+k periods before the unit's first treated period.
*  Unchanged from med2s.do r3.8 (isolation-tested in
*  test_med2s_r2_mechanisms.do T1/T4).
program define _med2s_pseudotreat, sortpreserve
    syntax [if], TREATment(varname) UNITvar(varname numeric) TIMEvar(varname numeric) ///
        GAP(integer) K(integer) GEN(name)
    marksample touse, novarlist
    markout `touse' `treatment' `unitvar' `timevar'
    if (`gap' < 0 | `k' < 1) {
        display as error "gap() must be >= 0 and k() >= 1"
        exit 198
    }
    tempvar tix aix
    qui egen long `tix' = group(`timevar') if `touse'
    qui by `unitvar', sort: egen long `aix' = min(cond(`touse' & `treatment'==1, `tix', .))
    qui count if `touse' & `treatment'==0 & !missing(`aix') & `tix' > `aix'
    if (r(N) > 0) {
        display as error "placebo requires absorbing treatment: " r(N) " untreated row(s) occur after their unit's first treated period"
        exit 459
    }
    capture drop `gen'
    qui gen byte `gen' = `treatment' if `touse'
    qui replace `gen' = 1 if `touse' & `treatment'==0 & !missing(`aix') & ///
        inrange(`aix' - `tix', `gap'+1, `gap'+`k')
end
