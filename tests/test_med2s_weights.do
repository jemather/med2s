*------------------------------------------------------------------------------
* test_med2s_weights.do  --  med2s 1.1.0 weights test, REVISION r4 (2026-12-27)
*   r4  draws stamp 1.1.0 (1.1.1 folded into 1.1.0)
*   r3  draws stamp 1.1.1
*   r2  D: med2s_diag with weights
*
* Self-contained: needs only this repository. Run from the repository root,
* or set global MED2S_REPO first:
*
*     cd med2s
*     stata-mp -b do tests/test_med2s_weights.do
*
* Exits 9 if any check fails. Checks:
*   U  unit weights: [pw=1] reproduces the unweighted run (every returned
*      scalar, 1e-10); [aw=2.5] equals [pw=1] (scale invariance); aw = pw
*   F  isolation: integer weights constant within unit give the same point
*      estimates and moments as the panel in which each unit is copied w
*      times (each copy its own unit and cluster)
*   H  hand computations under weights: first stage = weighted explicit-
*      dummy OLS, Total, a, the four placebo moments (weighted df), b
*      rebuilt, weighted influence SE of d
*   Z  weight-0 units equal leaving those units out
*   E  error paths: weights varying within unit (459), negative weights (402)
*   B  bootstrap: med2s_ci [pw=1] draws equal the unweighted draws (same
*      seed); weighted draws are stamped with the weight
*      (and a quoted saving() path with a space works: a 1.0.0 bug)
*   D  med2s_diag: [pw=1] = unweighted (every scalar and the placebo grid);
*      rescaling changes nothing; integer weights = units copied w times
*      WITHIN their cluster, which leaves every cluster sum unchanged, so the
*      SEs must match too: med2s's se(d) and placebo-slope SE, the
*      anticipation SEs, the joint-growth SEs and the delta-method term;
*      weights varying within unit are refused
*   R  recovery: unit effects that differ with the weight; the weighted run
*      recovers the weighted truth over 30 panels, the unweighted run misses it
*------------------------------------------------------------------------------
clear all
set more off
version 16
display as txt "test_med2s_weights.do r4"
if (`"$MED2S_REPO"' == "") global MED2S_REPO `"`c(pwd)'"'
capture confirm file `"$MED2S_REPO/med2s.ado"'
if (_rc) {
    display as error "test_med2s_weights.do: run from the repository root or set global MED2S_REPO"
    exit 601
}
adopath ++ `"$MED2S_REPO"'
discard

global T_N 0
global T_FAIL 0
capture program drop _t
program define _t
    gettoken name 0 : 0
    local ok = `0'
    global T_N = $T_N + 1
    if (`ok') display as txt "PASS  `name'"
    else {
        display as error "FAIL  `name'"
        global T_FAIL = $T_FAIL + 1
    }
end
capture program drop _rel
program define _rel, rclass
    args a b
    * missing on both sides counts as equal; on one side as a difference of 1
    if (`a' >= . & `b' >= .) return scalar d = 0
    else if (`a' >= . | `b' >= .) return scalar d = 1
    else return scalar d = abs(`a' - `b') / max(1, abs(`b'))
end

*------------------------------------------------------------------------------
* DGP: test_med2s.do's, plus a unit weight w in {1, 2, 3}. With het, the
* unit's mediator shift a_i = .5 w and direct effect c_i = .25 w; otherwise
* a_i = 1, c_i = .5. b = .8 throughout.
*------------------------------------------------------------------------------
capture program drop _dgp
program define _dgp
    syntax , N(integer) T(integer) SEED(integer) [G(integer 0) HET]
    clear
    set seed `seed'
    qui set obs `n'
    gen long unit = _n
    gen long state = cond(`g' > 0, ceil(unit * `g' / `n'), unit)
    gen double first = cond(runiform() < .25, ., 5 + floor(runiform() * (`t' - 7)))
    gen double aM = rnormal()
    gen double aY = rnormal() + .5 * aM
    gen byte w = 1 + floor(3 * runiform())
    gen double ai = cond("`het'" != "", .5 * w, 1)
    gen double ci = cond("`het'" != "", .25 * w, .5)
    qui expand `t'
    bysort unit: gen int time = _n
    gen byte d = !missing(first) & time >= first
    bysort time: gen double lamM = rnormal() if _n == 1
    bysort time (lamM): replace lamM = lamM[1]
    bysort time: gen double lamY = rnormal() if _n == 1
    bysort time (lamY): replace lamY = lamY[1]
    sort unit time
    gen double eM = rnormal()
    gen double S  = d * (ai + rnormal())
    gen double m  = aM + lamM + eM + S
    gen double y  = aY + lamY + ci * d + .8 * S + .2 * eM + rnormal()
    drop aM aY lamM lamY eM S
    sort unit time
end

local SC total total_se a a_raw composition b_dev b_dev_unadj dev_nie dev_nde ///
    dev_nie_unadj dev_nde_unadj b_pl b_pl_se pl_n pl_total pl_a pl_adopt_idx ///
    real_adopt_idx pl_npre real_npre sshare lowsignal mom_c1 mom_v1 mom_c0 ///
    mom_v0 sig_d sig_se sig_t sig_F sig_G N ntreat unid_n sing_n

*==============================================================================
* U  unit weights
*==============================================================================
_dgp, n(150) t(12) seed(77) g(30)
gen double one = 1
gen double twohalf = 2.5
qui med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
foreach s of local SC {
    local A_`s' = r(`s')
}
qui med2s [pw=one], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
local P_wtype "`r(wtype)'"
foreach s of local SC {
    local P_`s' = r(`s')
}
* (_rel is rclass: collect every r() first, compare after)
local worst = 0
foreach s of local SC {
    _rel `A_`s'' `P_`s''
    if (r(d) > `worst') {
        local worst = r(d)
        local wname `s'
    }
}
_t "U [pw=1] = unweighted, every scalar (max rel. diff `=string(`worst', "%8.1e")' `wname')" (`worst' < 1e-10)
_t "U r(wtype) = pweight" ("`P_wtype'" == "pweight")
qui med2s [aw=twohalf], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
foreach s of local SC {
    local Q_`s' = r(`s')
}
local worst = 0
foreach s of local SC {
    _rel `P_`s'' `Q_`s''
    if (r(d) > `worst') local worst = r(d)
}
_t "U [aw=2.5] = [pw=1], every scalar (scale invariance, 1e-10)" (`worst' < 1e-10)
qui med2s [pw=w], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
foreach s of local SC {
    local W_`s' = r(`s')
}
qui med2s [aw=w], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
local same = 1
foreach s of local SC {
    if (`W_`s'' != r(`s')) local same = 0
}
_t "U [aw=w] = [pw=w] exactly" (`same')
_rel `W_b_dev' `A_b_dev'
_t "U non-constant weights change the estimate (b differs by > 1e-3)" (r(d) > 1e-3)

*==============================================================================
* F  integer weights = copying each unit w times
*==============================================================================
_dgp, n(150) t(12) seed(91)
qui med2s [pw=w], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(unit)
local FS total a a_raw b_dev b_dev_unadj dev_nie dev_nde mom_c1 mom_v1 mom_c0 ///
    mom_v0 sshare sig_d b_pl pl_total pl_a pl_adopt_idx real_adopt_idx pl_npre real_npre
foreach s of local FS {
    local W_`s' = r(`s')
}
preserve
qui expand w
bysort unit time: gen int copy = _n
egen long unit2 = group(unit copy)
qui med2s, outcome(y) mediator(m) absorb(unit2 time) treatment(d) cluster(unit2)
foreach s of local FS {
    local C_`s' = r(`s')
}
local worst = 0
foreach s of local FS {
    _rel `W_`s'' `C_`s''
    if (r(d) > `worst') {
        local worst = r(d)
        local wname `s'
    }
}
restore
_t "F weighted = copied units: `: word count `FS'' estimates and moments (max `=string(`worst', "%8.1e")' `wname', 1e-8)" (`worst' < 1e-8)

*==============================================================================
* H  hand computations under weights
*==============================================================================
_dgp, n(150) t(12) seed(77) g(30)
qui med2s [pw=w], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state) keepsingletons
foreach s in total a b_dev mom_c1 mom_v1 mom_c0 mom_v0 sig_d sig_se sig_G pl_n {
    local M_`s' = r(`s')
}
foreach v in y m {
    qui regress `v' i.unit i.time [aw=w] if d == 0
    qui predict double h_`v'
    gen double u_`v' = `v' - h_`v'
}
med2s_firststage y [pw=w], absorb(unit time) treatment(d) gen(fs_y)
gen double dd = abs(fs_y - u_y)
qui summarize dd
_t "H first stage = weighted explicit-dummy OLS (1e-8)" (r(max) < 1e-8)
qui summarize u_y if d == 1 [aw=w]
_rel `M_total' `=r(mean)'
_t "H Total = weighted mean treated residual of Y (1e-8)" (r(d) < 1e-8)
qui summarize u_m if d == 1 [aw=w]
local m1 = r(mean)
qui summarize u_m if d == 0 [aw=w]
_rel `M_a' `=`m1' - r(mean)'
_t "H a = weighted contrast of M residuals (1e-8)" (r(d) < 1e-8)

* weighted within-unit moments; df = sum(w) - sum over units of the unit's w
capture program drop _momw
program define _momw, rclass
    args uy um rows
    tempvar sw sy sm ry rm pxy pxx wu ut
    qui bysort unit: egen double `sw' = total(cond(`rows', w, .))
    qui bysort unit: egen double `sy' = total(cond(`rows', w * `uy', .))
    qui bysort unit: egen double `sm' = total(cond(`rows', w * `um', .))
    qui gen double `ry' = `uy' - `sy' / `sw' if `rows'
    qui gen double `rm' = `um' - `sm' / `sw' if `rows'
    qui gen double `pxy' = w * `ry' * `rm'
    qui gen double `pxx' = w * `rm'^2
    qui summarize `pxy', meanonly
    local sxy = r(sum)
    qui summarize `pxx', meanonly
    local sxx = r(sum)
    qui summarize w if `rows', meanonly
    local W = r(sum)
    qui bysort unit: gen byte `ut' = (_n == 1) & `sw' > 0 & `sw' < .
    qui summarize w if `ut', meanonly
    local df = `W' - r(sum)
    return scalar c = `sxy' / `df'
    return scalar v = `sxx' / `df'
    return scalar df = `df'
    capture drop __rm
    qui gen double __rm = `rm'
end
_momw u_y u_m "d == 1"
local c1 = r(c)
local v1 = r(v)
local df1 = r(df)
rename __rm rm1
_rel `M_mom_c1' `c1'
local e1 = r(d)
_rel `M_mom_v1' `v1'
_t "H treated moments cov1, v1, weighted df (1e-8)" (max(`e1', r(d)) < 1e-8)

bysort unit: egen double fa = min(cond(d == 1, time, .))
gen byte dp = d == 0 & !missing(fa) & inrange(fa - time, 2, 4)
foreach v in y m {
    qui regress `v' i.unit i.time [aw=w] if d == 0 & dp == 0
    qui predict double hp_`v'
    gen double up_`v' = `v' - hp_`v'
}
qui count if dp
_t "H placebo row count = pl_n (a row count, unweighted)" (r(N) == `M_pl_n')
_momw up_y up_m "dp == 1"
local c0 = r(c)
local v0 = r(v)
local df0 = r(df)
rename __rm rm0
_rel `M_mom_c0' `c0'
local e1 = r(d)
_rel `M_mom_v0' `v0'
_t "H placebo moments cov0, v0, weighted df (1e-8)" (max(`e1', r(d)) < 1e-8)
_rel `M_b_dev' `=(`c1' - `c0') / (`v1' - `v0')'
_t "H b = (cov1 - cov0)/(v1 - v0) rebuilt (1e-8)" (r(d) < 1e-8)

gen double e1 = rm1^2 if d == 1
qui summarize e1 [aw=w]
gen double z = w * (e1 - r(mean)) / `df1' if d == 1
gen double e0 = rm0^2 if dp == 1
qui summarize e0 [aw=w]
replace z = -w * (e0 - r(mean)) / `df0' if dp == 1
preserve
qui keep if !missing(z)
collapse (sum) z, by(state)
gen double z2 = z^2
qui summarize z2
local G = r(N)
local sehand = sqrt(`G' / (`G' - 1) * r(sum))
restore
_rel `M_sig_se' `sehand'
_t "H se(d) = weighted clustered influence formula (1e-8), G = 30" (r(d) < 1e-8 & `M_sig_G' == 30)

*==============================================================================
* Z  weight 0 = left out
*==============================================================================
_dgp, n(150) t(12) seed(5) g(30)
gen double w0 = cond(state <= 3, 0, w)
qui med2s [pw=w0], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
foreach s of local SC {
    local Z_`s' = r(`s')
}
qui med2s if state > 3 [pw=w], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
local same = 1
foreach s of local SC {
    if (`Z_`s'' != r(`s')) local same = 0
}
_t "Z weight-0 units = those units left out (exact)" (`same')

*==============================================================================
* E  error paths
*==============================================================================
gen double wv = w + (time > 6)
capture med2s [pw=wv], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
_t "E weights varying within unit (459)" (_rc == 459)
gen double wn = cond(unit == 1, -1, w)
capture med2s [pw=wn], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
_t "E negative weights (402)" (_rc == 402)
capture med2s [fw=w], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
_t "E fweights not allowed (101)" (_rc == 101)

*==============================================================================
* B  bootstrap pass-through
*==============================================================================
tempfile d0 d1 d2
_dgp, n(150) t(12) seed(77) g(30)
gen double one = 1
qui med2s_ci, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state) ///
    reps(20) seed(5) dots(100) saving(`d0')
qui med2s_ci [pw=one], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state) ///
    reps(20) seed(5) dots(100) saving(`d1')
qui med2s_ci [pw=w], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state) ///
    reps(20) seed(5) dots(100) saving(`d2')
local wnv = r(nvalid)
preserve
use `d0', clear
foreach v in total a b_dev dev_nie mom_v1 mom_v0 {
    rename `v' u_`v'
}
qui merge 1:1 rep using `d1', keepusing(total a b_dev dev_nie mom_v1 mom_v0) nogen
local worst = 0
foreach v in total a b_dev dev_nie mom_v1 mom_v0 {
    gen double dd_`v' = abs(`v' - u_`v') / max(1, abs(u_`v'))
    qui summarize dd_`v'
    if (r(max) > `worst') local worst = r(max)
}
_t "B [pw=1] draws = unweighted draws, same seed (1e-10)" (`worst' < 1e-10 & _N == 20)
use `d2', clear
rename b_dev w_b_dev
qui merge 1:1 rep using `d0', keepusing(b_dev) nogen
qui count if abs(w_b_dev - b_dev) < 1e-10
_t "B weighted draws differ from unweighted draws in every rep" (r(N) == 0 & _N == 20)
local wt : char _dta[med2s_wtype]
local we : char _dta[med2s_wexp]
local rev : char _dta[med2s_rev]
display as txt "  draws: nvalid `wnv', wtype `wt', wexp [`we'], rev `rev'"
_t "B weighted draws: 20 valid, stamped pweight, = w, 1.1.0" (`wnv' == 20 & "`wt'" == "pweight" & strtrim("`we'") == "= w" & "`rev'" == "1.1.0")
restore
local spf `"`c(tmpdir)'/med2s w test.dta"'
capture erase `"`spf'"'
capture noisily med2s_ci [pw=w], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state) ///
    reps(3) seed(5) dots(100) saving(`"`spf'"', replace)
local rc = _rc
capture confirm file `"`spf'"'
_t "B quoted saving() path with a space (rc `rc')" (`rc' == 0 & _rc == 0)
capture erase `"`spf'"'

*==============================================================================
* D  med2s_diag with weights
*==============================================================================
local DS ant_total ant_total_se ant_a ant_a_se ant_flag trend_m_f trend_m_p trend_y_f ///
    trend_m_t trend_slope trend_corr growth_ne growth_a_slope growth_a_se growth_nde_slope ///
    growth_nde_se growth_b_se growth_nde_bcov growth_bdiff growth_esdiff cl_G cl_G_eff
_dgp, n(150) t(12) seed(77) g(30)
gen double one = 1
gen double twohalf = 2.5
local dcall outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
qui med2s_diag, `dcall'
foreach s of local DS {
    local A_`s' = r(`s')
}
tempname PA PB
matrix `PA' = r(placebo)
qui med2s_diag [pw=one], `dcall'
foreach s of local DS {
    local P_`s' = r(`s')
}
matrix `PB' = r(placebo)
local worst = 0
foreach s of local DS {
    if (inlist("`s'", "growth_bdiff", "growth_esdiff")) continue
    _rel `A_`s'' `P_`s''
    if (r(d) > `worst') {
        local worst = r(d)
        local wname `s'
    }
}
_t "D [pw=1] = unweighted diag (max rel. diff `=string(`worst', "%8.1e")' `wname', 1e-10)" (`worst' < 1e-10)
_t "D [pw=1] placebo grid = unweighted (1e-10)" (mreldif(`PA', `PB') < 1e-10)
qui med2s_diag [aw=twohalf], `dcall'
foreach s of local DS {
    local Q_`s' = r(`s')
}
local worst = 0
foreach s of local DS {
    if (inlist("`s'", "growth_bdiff", "growth_esdiff")) continue
    _rel `P_`s'' `Q_`s''
    if (r(d) > `worst') local worst = r(d)
}
_t "D [aw=2.5] = [pw=1] diag (scale invariance, 1e-10)" (`worst' < 1e-10)

* integer weights = copies within the cluster
local MS total a b_dev mom_c1 mom_v1 mom_c0 mom_v0 sig_d sig_se sig_t b_pl b_pl_se sig_G
qui med2s [pw=w], `dcall'
foreach s of local MS {
    local WM_`s' = r(`s')
}
qui med2s_diag [pw=w], `dcall'
foreach s of local DS {
    local WD_`s' = r(`s')
}
tempname PW PC
matrix `PW' = r(placebo)
_t "D weighted: b rebuilt for the delta term = med2s's b; event study = profiles (1e-12)" ///
    (`WD_growth_bdiff' < 1e-12 & `WD_growth_esdiff' < 1e-12)
preserve
qui expand w
bysort unit time: gen int copy = _n
egen long unit2 = group(unit copy)
qui med2s, outcome(y) mediator(m) absorb(unit2 time) treatment(d) cluster(state)
foreach s of local MS {
    local CM_`s' = r(`s')
}
qui med2s_diag, outcome(y) mediator(m) absorb(unit2 time) treatment(d) cluster(state)
foreach s of local DS {
    local CD_`s' = r(`s')
}
matrix `PC' = r(placebo)
restore
local worst = 0
foreach s of local MS {
    _rel `WM_`s'' `CM_`s''
    if (r(d) > `worst') {
        local worst = r(d)
        local wname `s'
    }
}
_t "D med2s weighted = copies within cluster, incl. se(d), t_d, placebo-slope SE (max `=string(`worst', "%8.1e")' `wname', 1e-8)" (`worst' < 1e-8)
local worst = 0
foreach s in ant_total ant_total_se ant_a ant_a_se trend_slope trend_corr growth_ne ///
    growth_a_slope growth_a_se growth_nde_slope growth_nde_se growth_b_se growth_nde_bcov cl_G cl_G_eff {
    _rel `WD_`s'' `CD_`s''
    if (r(d) > `worst') {
        local worst = r(d)
        local wname `s'
    }
}
_t "D diag weighted = copies within cluster, point values and every SE (max `=string(`worst', "%8.1e")' `wname', 1e-8)" (`worst' < 1e-8)
* placebo grid: every column but N (a row count)
local worst = 0
forvalues i = 1/`=rowsof(`PW')' {
    foreach j in 1 2 4 5 6 7 8 9 10 11 {
        _rel `=`PW'[`i',`j']' `=`PC'[`i',`j']'
        if (r(d) > `worst') local worst = r(d)
    }
}
_t "D placebo grid weighted = copies within cluster (1e-8)" (`worst' < 1e-8)
gen double wv = w + (time > 6)
capture med2s_diag [pw=wv], `dcall'
_t "D weights varying within unit refused (459)" (_rc == 459)

*==============================================================================
* R  recovery of the weighted truth
*==============================================================================
tempname P
tempfile rec
postfile `P' ea en ed et ua un using `rec'
forvalues r = 1/30 {
    _dgp, n(200) t(12) seed(`=3000 + `r'') het
    qui summarize ai if d == 1 [aw=w]
    local ta = r(mean)
    qui summarize ci if d == 1 [aw=w]
    local tc = r(mean)
    qui med2s [pw=w], outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(unit)
    local ea = r(a) - `ta'
    local en = r(dev_nie) - .8 * `ta'
    local ed = r(dev_nde) - `tc'
    local et = r(total) - (.8 * `ta' + `tc')
    qui med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(unit)
    post `P' (`ea') (`en') (`ed') (`et') (r(a) - `ta') (r(dev_nie) - .8 * `ta')
}
postclose `P'
preserve
use `rec', clear
foreach v in ea en ed et {
    qui summarize `v'
    local err = abs(r(mean))
    local mcse = r(sd) / sqrt(r(N))
    display as txt "  `v': mean error " %7.4f r(mean) "  MC se " %6.4f `mcse'
    _t "R weighted `v' recovers the weighted truth (|bias| < 4 MC se and < .05)" (`err' < 4 * `mcse' & `err' < .05 & r(N) == 30)
}
qui summarize ua
display as txt "  unweighted a: mean error vs weighted truth " %7.4f r(mean)
_t "R unweighted a misses the weighted truth (error < -.1)" (r(mean) < -.1)
restore

*==============================================================================
display as txt _n "test_med2s_weights.do: $T_N checks, $T_FAIL failed"
if ($T_FAIL > 0) exit 9
