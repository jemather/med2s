*! _med2s_antic 1.0.0  2026-11-30  med2s package
*  1.0.0  first public release; no code change from dev 4.0 (2026-09-22).
*  anticipation(p): set touse() to 0 on untreated rows within p periods BEFORE
*  each unit's first treated period. Returns r(n), the number of rows dropped.
*  Requires absorbing treatment. Factored out of med2s.do r3.7/r3.8 unchanged,
*  so med2s and med2s_diag drop exactly the same rows.
*  Known edge: the period index is group(timevar) over the touse sample, so a
*  calendar period dropped for EVERY unit (one adoption cohort and no
*  never-treated units) would shift later indices by one.
program define _med2s_antic, rclass sortpreserve
    syntax , TOUSE(varname) TREATment(varname) UNITvar(varname numeric) ///
        TIMEvar(varname numeric) P(integer)

    if (`p' < 0) {
        display as error "anticipation() must be >= 0"
        exit 198
    }
    if (`p' == 0) {
        return scalar n = 0
        exit
    }
    tempvar atix aaix
    qui egen long `atix' = group(`timevar') if `touse'
    qui by `unitvar', sort: egen long `aaix' = min(cond(`touse' & `treatment'==1, `atix', .))
    qui count if `touse' & `treatment'==0 & !missing(`aaix') & `atix' > `aaix'
    if (r(N) > 0) {
        display as error "anticipation() requires absorbing treatment: " r(N) " untreated row(s) occur after their unit's first treated period"
        exit 459
    }
    qui count if `touse' & `treatment'==0 & !missing(`aaix') & ///
        inrange(`aaix' - `atix', 1, `p')
    local n = r(N)
    qui replace `touse' = 0 if `treatment'==0 & !missing(`aaix') & ///
        inrange(`aaix' - `atix', 1, `p')
    return scalar n = `n'
end
