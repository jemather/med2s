*------------------------------------------------------------------------------
* test_med2s.do  --  med2s 1.1.0 package test, REVISION r6 (2026-12-27)
*   r6  versions renumbered: draws stamp 1.1.0 (1.1.1 and 1.1.2 folded into 1.1.0)
*   r5  one treated cluster (G): what a bootstrap draw sees when it picks one
*   r4  draws stamp 1.1.1; med2s_ci's own loop: rc in the draws, r(nundef),
*       r(nfail) (B); a panel where some reps fail (B)
*   r3  draws stamp 1.1.0; weights are tested in tests/test_med2s_weights.do
*   r2  singleton screen (S); hand checks run with keepsingletons
*
* Self-contained: needs only this repository (did2s optional). Run from the
* repository root, or set global MED2S_REPO first:
*
*     cd med2s
*     stata-mp -b do tests/test_med2s.do
*
* Exits 9 if any check fails. Checks:
*   R  recovery: placebo-adjusted a, b, NIE, NDE, Total averaged over 30
*      seeded panels with a known mechanism, where the unadjusted b is biased
*   H  hand computations on one panel: first stage = explicit-dummy OLS,
*      Total, a, the four placebo moments, b rebuilt, influence SE of d,
*      sig_F = t_d^2; the joint-growth test's variance identity
*   D  Total = did2s ATT (static spec), if did2s is installed; else skipped
*   I  identification screen on a disconnected panel; nothing dropped on a
*      connected one; med2s leaves the RNG state untouched
*   S  singleton screen: main and placebo first stages; keepsingletons
*   E  error paths: non-binary treatment, non-absorbing treatment, no
*      pseudo-treated rows, bpath()
*   W  workflow: med2s_diag, med2s_ci (reproducible with seed()), saving(),
*      med2s_report, med2s_sens
*   G  one treated cluster: point estimates returned, clustered SE 0, t_d
*      missing, flagged; med2s_ci runs
*------------------------------------------------------------------------------
clear all
set more off
version 16
display as txt "test_med2s.do r6"
if (`"$MED2S_REPO"' == "") global MED2S_REPO `"`c(pwd)'"'
capture confirm file `"$MED2S_REPO/med2s.ado"'
if (_rc) {
    display as error "test_med2s.do: run from the repository root or set global MED2S_REPO"
    exit 601
}
adopath ++ `"$MED2S_REPO"'
discard

global T_N 0
global T_FAIL 0
global T_SKIP 0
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
    confirm number `a'
    confirm number `b'
    return scalar d = abs(`a' - `b') / max(1, abs(`b'))
end

*------------------------------------------------------------------------------
* DGP (same structure as the simulation DGP):
*   M = aM_i + lamM_t + eM + S,      S = D (a + sdeta eta)   (treatment-induced)
*   Y = aY_i + lamY_t + D c + b S + bn eM + eY
* Truth on treated rows: a = 1, b = .8, NIE = .8, NDE = c = .5, Total = 1.3.
* The ordinary mediator variation eM relates to Y with slope bn = .2, so the
* unadjusted within b-path is about (.8 + .2)/2 = .5.
*------------------------------------------------------------------------------
capture program drop _dgp
program define _dgp
    syntax , N(integer) T(integer) SEED(integer) [G(integer 0) SDETA(real 1)]
    clear
    set seed `seed'
    qui set obs `n'
    gen long unit = _n
    gen long state = cond(`g' > 0, ceil(unit * `g' / `n'), unit)
    gen double first = cond(runiform() < .25, ., 5 + floor(runiform() * (`t' - 7)))
    gen double aM = rnormal()
    gen double aY = rnormal() + .5 * aM
    qui expand `t'
    bysort unit: gen int time = _n
    gen byte d = !missing(first) & time >= first
    bysort time: gen double lamM = rnormal() if _n == 1
    bysort time (lamM): replace lamM = lamM[1]
    bysort time: gen double lamY = rnormal() if _n == 1
    bysort time (lamY): replace lamY = lamY[1]
    * fix the row order before row-level draws (sort breaks ties arbitrarily)
    sort unit time
    gen double eM = rnormal()
    gen double S  = d * (1 + `sdeta' * rnormal())
    gen double m  = aM + lamM + eM + S
    gen double y  = aY + lamY + .5 * d + .8 * S + .2 * eM + rnormal()
    drop aM aY lamM lamY eM S
    sort unit time
end

*==============================================================================
* R  recovery over 30 panels
*==============================================================================
tempname P
tempfile rec
postfile `P' total a b nie nde bun unid using `rec'
forvalues r = 1/30 {
    _dgp, n(200) t(12) seed(`=1000 + `r'')
    qui med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(unit)
    post `P' (r(total)) (r(a)) (r(b_dev)) (r(dev_nie)) (r(dev_nde)) (r(b_dev_unadj)) (r(unid_n))
}
postclose `P'
preserve
use `rec', clear
local allok = 1
foreach v in total a b nie nde {
    local tru = cond("`v'" == "total", 1.3, cond("`v'" == "a", 1, ///
        cond("`v'" == "b", .8, cond("`v'" == "nie", .8, .5))))
    qui summarize `v'
    local err = abs(r(mean) - `tru')
    local mcse = r(sd) / sqrt(r(N))
    display as txt "  `v': mean " %7.4f r(mean) "  truth " %5.2f `tru' "  MC se " %6.4f `mcse'
    _t "R `v' recovered (|bias| < 4 MC se and < .05)" (`err' < 4 * `mcse' & `err' < .05 & r(N) == 30)
}
qui summarize bun
_t "R unadjusted b is biased toward the ordinary slope (mean < .6)" (r(mean) < .6)
qui summarize unid
_t "R connected panels: identification screen drops nothing" (r(max) == 0)
restore

*==============================================================================
* H  hand computations on one panel
*==============================================================================
* (keepsingletons: the hand placebo first stage below is a plain regress)
_dgp, n(150) t(12) seed(77) g(30)
qui med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state) keepsingletons
foreach s in total a b_dev mom_c1 mom_v1 mom_c0 mom_v0 sig_d sig_se sig_t sig_F sig_G pl_n {
    local M_`s' = r(`s')
}

* first stage by explicit-dummy OLS on untreated rows
foreach v in y m {
    qui regress `v' i.unit i.time if d == 0
    qui predict double h_`v'
    gen double u_`v' = `v' - h_`v'
}
med2s_firststage y, absorb(unit time) treatment(d) gen(fs_y)
gen double dd = abs(fs_y - u_y)
qui summarize dd
_t "H first stage = explicit-dummy OLS (1e-8)" (r(max) < 1e-8)
qui summarize u_y if d == 1
_rel `M_total' `=r(mean)'
_t "H Total = mean treated residual of Y (1e-8)" (r(d) < 1e-8)
qui summarize u_m if d == 1
local m1 = r(mean)
qui summarize u_m if d == 0
local ah = `m1' - r(mean)
_rel `M_a' `ah'
_t "H a = treated minus untreated mean residual of M (1e-8)" (r(d) < 1e-8)

* treated-row moments: within-unit (demeaned) covariance and variance over n - units
capture program drop _mom
program define _mom, rclass
    args uy um rows
    tempvar my mm ry rm pxy pxx ut
    qui bysort unit: egen double `my' = mean(cond(`rows', `uy', .))
    qui bysort unit: egen double `mm' = mean(cond(`rows', `um', .))
    qui gen double `ry' = `uy' - `my' if `rows'
    qui gen double `rm' = `um' - `mm' if `rows'
    qui gen double `pxy' = `ry' * `rm'
    qui gen double `pxx' = `rm'^2
    qui summarize `pxy', meanonly
    local sxy = r(sum)
    qui summarize `pxx'
    local sxx = r(sum)
    local n = r(N)
    qui bysort unit: gen byte `ut' = (_n == 1) & `my' < .
    qui count if `ut'
    local df = `n' - r(N)
    return scalar c = `sxy' / `df'
    return scalar v = `sxx' / `df'
    return scalar df = `df'
    capture drop __rm
    qui gen double __rm = `rm'
end
_mom u_y u_m "d == 1"
local c1 = r(c)
local v1 = r(v)
local df1 = r(df)
rename __rm rm1
_rel `M_mom_c1' `c1'
local e1 = r(d)
_rel `M_mom_v1' `v1'
_t "H treated moments cov1, v1 (1e-8)" (max(`e1', r(d)) < 1e-8)

* pseudo-treated rows: 2..4 periods before adoption (adjgap 1, adjk 3)
bysort unit: egen double fa = min(cond(d == 1, time, .))
gen byte dp = d == 0 & !missing(fa) & inrange(fa - time, 2, 4)
foreach v in y m {
    qui regress `v' i.unit i.time if d == 0 & dp == 0
    qui predict double hp_`v'
    gen double up_`v' = `v' - hp_`v'
}
qui count if dp
_t "H placebo row count = pl_n" (r(N) == `M_pl_n')
_mom up_y up_m "dp == 1"
local c0 = r(c)
local v0 = r(v)
local df0 = r(df)
rename __rm rm0
_rel `M_mom_c0' `c0'
local e1 = r(d)
_rel `M_mom_v0' `v0'
_t "H placebo moments cov0, v0 (1e-8)" (max(`e1', r(d)) < 1e-8)
local bh = (`c1' - `c0') / (`v1' - `v0')
_rel `M_b_dev' `bh'
_t "H b = (cov1 - cov0)/(v1 - v0) rebuilt (1e-8)" (r(d) < 1e-8)

* influence SE of d = v1 - v0, clustered
qui summarize rm1 if d == 1
gen double e1 = rm1^2 if d == 1
qui summarize e1
gen double z = (e1 - r(mean)) / `df1' if d == 1
gen double e0 = rm0^2 if dp == 1
qui summarize e0
replace z = -(e0 - r(mean)) / `df0' if dp == 1
preserve
qui keep if !missing(z)
collapse (sum) z, by(state)
gen double z2 = z^2
qui summarize z2
local G = r(N)
local sehand = sqrt(`G' / (`G' - 1) * r(sum))
restore
_rel `M_sig_se' `sehand'
_t "H se(d) = clustered influence formula (1e-8), G = 30" (r(d) < 1e-8 & `M_sig_G' == 30)
_t "H sig_F = t_d^2" (abs(`M_sig_F' - `M_sig_t'^2) < 1e-10)

* a panel with no treatment-induced variance: t_d is negative there
_dgp, n(150) t(12) seed(8) sdeta(0)
qui med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(unit)
_t "H sig_F = t_d^2 >= 0 when t_d < 0 (t_d = `=string(r(sig_t), "%6.3f")')" ///
    (r(sig_t) < 0 & r(sig_F) > 0 & abs(r(sig_F) - (r(sig_t))^2) < 1e-10)
_t "H no treatment-induced variance: flagged low-signal" (r(lowsignal) == 1)

* joint-growth variance identity: nde_se^2 = fixed^2 + s_A^2 b_se^2 - 2 s_A bcov
_dgp, n(150) t(12) seed(77) g(30)
qui med2s_diag, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state) tests(trend)
local lhs = r(growth_nde_se)^2
local rhs = r(growth_nde_se_fixed)^2 + r(growth_a_slope)^2 * r(growth_b_se)^2 - 2 * r(growth_a_slope) * r(growth_nde_bcov)
_rel `lhs' `rhs'
_t "H joint-growth variance identity (1e-10)" (r(d) < 1e-10)

*==============================================================================
* D  Total = did2s ATT (static), when did2s is installed
*==============================================================================
capture which did2s
if (_rc) {
    display as txt "SKIP  D did2s not installed (ssc install did2s to run this check)"
    global T_SKIP = $T_SKIP + 1
}
else {
    qui med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
    local tot = r(total)
    capture qui did2s y, first_stage(i.unit i.time) second_stage(d) treatment(d) cluster(state)
    if (_rc) {
        display as txt "SKIP  D did2s did not run (rc " _rc ")"
        global T_SKIP = $T_SKIP + 1
    }
    else {
        local bd = _b[d]
_rel `tot' `bd'
        _t "D Total = did2s ATT (1e-6)" (r(d) < 1e-6)
    }
}

*==============================================================================
* I  identification screen
*   Block A: units 1-30 observed in periods 1-10, all adopt at 6.
*   Block B: units 31-80 observed in periods 6-15; 31-55 adopt at 9-12, the
*   rest never. Untreated rows form two components (A: periods 1-5, B:
*   periods 6-15), and A's 150 treated rows have unit in A, period in B.
*==============================================================================
clear
set seed 20261130
qui set obs 80
gen long unit = _n
gen byte block = cond(unit <= 30, 1, 2)
gen double first = cond(block == 1, 6, cond(unit <= 55, 9 + mod(unit, 4), .))
gen double ai = rnormal()
qui expand 10
bysort unit: gen int time = _n + cond(block == 1, 0, 5)
gen byte d = !missing(first) & time >= first
gen double lt = sin(time)
gen double m = ai + lt + d * (1 + rnormal()) + rnormal()
gen double y = .5 * ai + .5 * lt + .5 * d + .8 * m + rnormal()
qui count if block == 1 & d == 1
local ncross = r(N)

qui med2s_firststage y, absorb(unit time) treatment(d) gen(fs_y)
_t "I first stage flags exactly the `ncross' cross-component treated rows" (r(nunid) == `ncross')
qui count if missing(fs_y) & block == 1 & d == 1
local a1 = r(N)
qui count if missing(fs_y)
_t "I the dropped rows are block A's treated rows" (`a1' == `ncross' & r(N) == `ncross')

qui med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(unit)
local tot = r(total)
local aa = r(a)
_t "I med2s reports unid_n = `ncross'" (r(unid_n) == `ncross')
* after the screen the estimates no longer depend on the normalization
foreach base in 1 6 {
    foreach v in y m {
        qui regress `v' ib1.unit ib`base'.time if d == 0
        qui predict double h`v'`base'
        gen double u`v'`base' = `v' - h`v'`base'
    }
    qui summarize uy`base' if d == 1 & block == 2
    local t`base' = r(mean)
    qui summarize um`base' if d == 1 & block == 2
    local m1 = r(mean)
    qui summarize um`base' if d == 0
    local a`base' = `m1' - r(mean)
}
_rel `tot' `t1'
local e1 = r(d)
_rel `tot' `t6'
_t "I Total = identified rows' mean under both normalizations (1e-8)" (max(`e1', r(d)) < 1e-8)
_rel `aa' `a1'
local e1 = r(d)
_rel `aa' `a6'
_t "I a = identified rows' contrast under both normalizations (1e-8)" (max(`e1', r(d)) < 1e-8)

* keepnoid turns the screens off (expert use)
capture drop fs_k
med2s_firststage y, absorb(unit time) treatment(d) gen(fs_k) keepnoid
_t "I keepnoid skips the identification screen" (r(nunid) == 0)

* RNG state is untouched (the probe is deterministic)
_dgp, n(100) t(10) seed(9)
local s0 = c(rngstate)
qui med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(unit)
_t "I med2s leaves the RNG state unchanged" (`"`s0'"' == `"`c(rngstate)'"')

*==============================================================================
* S  singleton screen (reghdfe convention, to a fixed point)
*   Unit 1 has exactly one untreated row (it adopts in period 2): that row is
*   a singleton, so it goes, and unit 1's treated rows lose their
*   counterfactual. keepsingletons keeps them.
*==============================================================================
_dgp, n(100) t(10) seed(31)
qui replace d = (time >= 2) if unit == 1
qui count if unit == 1 & d == 1
local tr1 = r(N)
qui med2s_firststage y, absorb(unit time) treatment(d) gen(fs_s)
_t "S first stage: 1 singleton row peeled, `tr1' treated rows lost" (r(nsingle) == 1 & r(nsingle_tr) == `tr1')
qui count if unit == 1 & !missing(fs_s)
_t "S unit 1 has no residuals left" (r(N) == 0)
qui med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(unit)
_t "S med2s reports sing_n = 1, sing_lost = `tr1'" (r(sing_n) == 1 & r(sing_lost) == `tr1')
local nt = r(ntreat)
qui med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(unit) keepsingletons
_t "S keepsingletons keeps unit 1 (`tr1' more treated rows)" (r(sing_n) == 0 & r(ntreat) == `nt' + `tr1')
* placebo refit: the cohort adopting in period 5 keeps one untreated row once
* its placebo window (periods 1-3) is held out
_dgp, n(100) t(10) seed(32)
qui count if first == 5 & time == 4
local c5 = r(N)
qui med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(unit)
local pl = r(pl_n)
_t "S placebo refit: the period-5 cohort's `c5' units peeled, 3 rows each lost" ///
    (r(pl_sing_n) == `c5' & r(pl_sing_lost) == 3 * `c5')
qui med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(unit) keepsingletons
_t "S keepsingletons restores those placebo rows" (r(pl_n) == `pl' + 3 * `c5' & r(pl_sing_n) == 0)

*==============================================================================
* E  error paths
*==============================================================================
_dgp, n(100) t(10) seed(11)
capture med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) bpath(fi)
_t "E bpath() is rejected (198)" (_rc == 198)
capture med2s, outcome(y) mediator(m) absorb(unit time) treatment(d) adjgap(30)
_t "E no pseudo-treated rows (2000)" (_rc == 2000)
preserve
qui replace d = 2 in 1
capture med2s, outcome(y) mediator(m) absorb(unit time) treatment(d)
_t "E non-binary treatment (198)" (_rc == 198)
restore
preserve
qui bysort unit (time): replace d = 0 if d == 1 & d[_n - 1] == 1 & mod(_n, 2) == 0
capture med2s, outcome(y) mediator(m) absorb(unit time) treatment(d)
_t "E non-absorbing treatment (459)" (_rc == 459)
restore

*==============================================================================
* W  workflow commands
*==============================================================================
_dgp, n(120) t(12) seed(21) g(24)
capture noisily med2s_diag, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state)
_t "W med2s_diag runs (all tests)" (_rc == 0)
tempfile dr1 dr2
qui med2s_ci, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state) ///
    reps(50) seed(123) dots(0) saving(`dr1')
local lo1 = r(dev_nie_lo)
local nv = r(nvalid)
local nfail1 = r(nfail)
local nund1 = r(nundef)
qui med2s_ci, outcome(y) mediator(m) absorb(unit time) treatment(d) cluster(state) ///
    reps(50) seed(123) dots(0) saving(`dr2')
_t "W med2s_ci: 50 valid reps, identical with the same seed" (`nv' == 50 & `lo1' == r(dev_nie_lo))
preserve
use `dr1', clear
local rev : char _dta[med2s_rev]
_t "W draws file has 50 reps and is stamped 1.1.0" (_N == 50 & "`rev'" == "1.1.0")
qui count if rc == 0
local nrc0 = r(N)
qui count if rc == 0 & missing(b_dev)
_t "B draws carry rc = 0 on every rep; r(nfail) 0; r(nundef) = reps with b missing" ///
    (`nrc0' == 50 & `nfail1' == 0 & `nund1' == r(N))
restore
capture noisily med2s_report `dr1'
_t "W med2s_report runs" (_rc == 0)
capture noisily med2s_sens using `dr1'
_t "W med2s_sens runs" (_rc == 0)

*==============================================================================
*-> B: a panel with 2 treated clusters of 40; reps that draw neither fail
*   (no pseudo-treated rows, r(2000)) and must be recorded, not hidden
preserve
clear
set seed 77
set obs 40
gen st = _n
gen adopt = cond(_n <= 2, 6 + _n, .)
expand 5
bysort st: gen unit = st*10 + _n
expand 12
bysort unit: gen year = _n
gen d = !missing(adopt) & year >= adopt
gen double m = d*(1 + rnormal()) + rnormal()
gen double y = 0.8*m + 0.5*d + rnormal()
tempfile drf
qui med2s_ci, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(st) ///
    reps(50) seed(4242) dots(0) saving(`drf')
local nf = r(nfail)
local nvf = r(nvalid)
use `drf', clear
qui count if rc != 0
local nrc = r(N)
qui count if rc != 0 & !missing(total)
_t "B failed reps: r(nfail) > 0 = draws with rc != 0, all missing; nvalid = the rest" ///
    (`nf' > 0 & `nf' == `nrc' & r(N) == 0 & `nvf' == 50 - `nf')
restore

*==============================================================================
* G  one treated cluster: the example panel cut to state 1 (treated) and the
*   never-treated states 31-40 (660 rows, 11 clusters). A bootstrap draw that
*   picks one treated cluster is this computation. Python and R are tested
*   against the same panel (med2s-py tests/stata/stata_g1_reference.do).
*==============================================================================
preserve
import delimited using `"$MED2S_REPO/examples/med2s_example.csv"', clear asdouble
qui keep if state == 1 | state >= 31
capture noisily med2s, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state)
local rc = _rc
_t "G one treated cluster: med2s runs, Total, a, b, NIE, NDE returned" ///
    (`rc' == 0 & !missing(r(total)) & !missing(r(a)) & !missing(r(b_dev)) ///
     & !missing(r(dev_nie)) & !missing(r(dev_nde)))
_t "G one treated cluster: b_pl_se 0, sig_G 1, sig_se missing, lowsignal 1" ///
    (r(b_pl_se) == 0 & r(sig_G) == 1 & missing(r(sig_se)) & r(lowsignal) == 1)
qui med2s_ci, outcome(y) mediator(m) absorb(unit year) treatment(d) cluster(state) ///
    reps(50) seed(4242) dots(0)
_t "G one treated cluster: med2s_ci runs; nvalid + nfail = 50, nvalid > 0" ///
    (r(nvalid) > 0 & r(nvalid) + r(nfail) == 50)
restore

display as txt _n "test_med2s.do: $T_N checks, $T_FAIL failed, $T_SKIP skipped"
if ($T_FAIL > 0) exit 9
