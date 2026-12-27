*! _med2s_trow 1.1.0  2026-12-16  med2s package
*  1.1.0  (2026-12-16) new. One row of a med2s results table: a right-aligned label, a
*         vertical rule, then each value in an 11-wide %9.0g column (as regress); n()
*         appends a count in %11.0fc. fmt() takes one format per value; the
*         last one repeats. Shared by med2s, med2s_ci, med2s_diag.
*    _med2s_trow "label" value [value ...] [, n(#) fmt(%fmt [%fmt ...])]
program define _med2s_trow
    syntax anything(name=args) [, N(string) FMT(string)]
    if ("`fmt'" == "") local fmt %9.0g
    gettoken lab vals : args
    display as txt %12s `"`lab'"' " {c |}" _c
    local f : word 1 of `fmt'
    local j = 0
    foreach v of local vals {
        local ++j
        local fj : word `j' of `fmt'
        if ("`fj'" != "") local f `fj'
        display as res "  " `f' `v' _c
    }
    if ("`n'" != "") display as res " " %10.0fc `n' _c
    display ""
end
