*! _med2s_nlev 1.1.0  2026-12-16  med2s package
*  1.1.0  (2026-12-16) new. Number of distinct values of a variable (numeric or string)
*         over the rows in if, counted in Mata without sorting the data, and
*         with the sort seed saved and restored: sorting (also Mata's) draws
*         from the sort seed that breaks ties in later sorts, which moved
*         some returned SEs in the 15th digit. The display counts (clusters,
*         units) must not touch results.
*    _med2s_nlev varname [if]   ->  r(n)
program define _med2s_nlev, rclass
    syntax varname [if]
    local ss = c(sortseed)
    marksample touse, strok novarlist
    capture confirm string variable `varlist'
    if (_rc) mata: st_local("n", strofreal(rows(uniqrows(st_data(., "`varlist'", "`touse'")))))
    else     mata: st_local("n", strofreal(rows(uniqrows(st_sdata(., "`varlist'", "`touse'")))))
    set sortseed `ss'
    return scalar n = `n'
end
