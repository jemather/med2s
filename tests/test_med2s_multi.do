*------------------------------------------------------------------------------
* test_med2s_multi.do  --  med2s with several mediators, r2 (2026-12-28, branch
* multimed). r6: review fixes (R). r5: med2s_sens, med2s_report (S). r4: med2s_diag (D). r3: med2s_ci (C). r2: the collinear pair's unadjusted b's are compared (missing). Compares Stata's med2s, mediator(M1 M2 [M3]) to the values of the
* Python prototype med2s_multi (med2s-py branch multimed), written by
* python tests/stata/make_multi_fixtures.py into tests/multimed/ (copied here).
*
* Run from the repository root, or set global MED2S_REPO first:
*     stata-mp -b do tests/test_med2s_multi.do
*
* Exits 9 if any check fails. Checks:
*   P  point estimates, 3 panels (K = 2, K = 3, an exactly collinear pair) x
*      11 specs x weighted or not, every returned value against Python
*   B  bootstrap replay: 25 fixed cluster draws per panel (K = 2, 3), med2s on
*      each resample against Python's draw
*   K  _med2s_multi with one mediator equals med2s's own single-mediator code
*   C  med2s_ci with two or more mediators: point values = med2s; each saved
*      draw = med2s on the same bsample draw, rebuilt by hand; percentile CIs
*      and the undefined count from the saved draws; weights passed through
*   D  med2s_diag with two or more mediators: every returned value and the
*      placebo grid against Python's med2s_multi_diag (3 panels, 7 specs,
*      weighted or not; plus mmg, where M2's joint-growth and unit-trend flags
*      fire)
*   S  med2s_sens and med2s_report with several mediators: on med2s_ci's
*      draws (mm3, 25 reps; mm2 weighted, 40 reps), the sensitivity table, the
*      joint and per-mediator breakdown shares and the report table against
*      Python's values on the same draws (replayed); pi() refused
*   R  review fixes: an x() variable constant within unit is omitted (b's not
*      missing; equal to Python and to the run without it); lean skips the
*      unadjusted b; a report file that will not open fails as before
*   E  refusals: version(levels), minsignal(), repeated mediator, outcome as
*      mediator, more than 9 mediators
*------------------------------------------------------------------------------
clear all
set more off
version 16
display as txt "test_med2s_multi.do r6"
if (`"$MED2S_REPO"' == "") global MED2S_REPO `"`c(pwd)'"'
capture confirm file `"$MED2S_REPO/med2s.ado"'
if (_rc) {
    display as error "test_med2s_multi.do: run from the repository root or set global MED2S_REPO"
    exit 601
}
adopath ++ `"$MED2S_REPO"'
discard
global FIX `"$MED2S_REPO/tests/multimed"'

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

* Python spec i (mm_specs.csv) as med2s options
local spec0  cluster(unit)
local spec1  cluster(state)
local spec2  adjust(none) cluster(state)
local spec3  anticipation(1) adjk(2) cluster(state)
local spec4  x(xc) cluster(state)
local spec5  covars(xc) cluster(state)
local spec6
local spec7  cluster(cl_str)
local spec8  x(xc) adjust(none) cluster(state)
local spec9  sigcrit(off) cluster(state)
local spec10 adjgap(0) adjk(4) cluster(state)

* post every value med2s returns under the Python name
capture program drop _postmm
program define _postmm
    args pf panel spec w K
    local tag ("`panel'") (`spec') (`w')
    foreach s in total N ntreat pl_n sig_lam sig_lam_se sig_lam_t sig_G lowsignal pd ///
        unid_n antic_n anticipation adjgap adjk sigcrit {
        post `pf' `tag' ("`s'") (r(`s'))
    }
    post `pf' `tag' ("nie") (r(dev_nie))
    post `pf' `tag' ("nde") (r(dev_nde))
    post `pf' `tag' ("nie_unadj") (r(dev_nie_unadj))
    post `pf' `tag' ("nde_unadj") (r(dev_nde_unadj))
    forvalues k = 1/`K' {
        post `pf' `tag' ("a`k'") (r(a_`k'))
        post `pf' `tag' ("b`k'") (r(b_dev_`k'))
        post `pf' `tag' ("nie_k`k'") (r(dev_nie_`k'))
        post `pf' `tag' ("b_unadj`k'") (r(b_dev_unadj_`k'))
        post `pf' `tag' ("b_unadj_se`k'") (r(b_dev_unadj_se_`k'))
        post `pf' `tag' ("nie_unadj_k`k'") (r(dev_nie_unadj_`k'))
        foreach s in sig_s sig_se sig_t lowsignal sshare {
            post `pf' `tag' ("`s'`k'") (r(`s'_`k'))
        }
    }
    capture confirm matrix r(S1)
    local hm = !_rc
    tempname S1 S0 c1 c0
    if (`hm') {
        matrix `S1' = r(S1)
        matrix `S0' = r(S0)
        matrix `c1' = r(c1)
        matrix `c0' = r(c0)
    }
    else {
        matrix `S1' = J(`K', `K', .)
        matrix `S0' = J(`K', `K', .)
        matrix `c1' = J(`K', 1, .)
        matrix `c0' = J(`K', 1, .)
    }
    forvalues j = 1/`K' {
        post `pf' `tag' ("c1_`j'") (`c1'[`j', 1])
        post `pf' `tag' ("c0_`j'") (`c0'[`j', 1])
        forvalues l = `j'/`K' {
            post `pf' `tag' ("S1_`j'`l'") (`S1'[`j', `l'])
            post `pf' `tag' ("S0_`j'`l'") (`S0'[`j', `l'])
        }
    }
end

* compare the posted values (file `1') with a reference (file `2') on keys `3'
capture program drop _cmpmm
program define _cmpmm, rclass
    args mine ref keys tol label
    preserve
    use `"`mine'"', clear
    merge 1:1 `keys' name using `"`ref'"', keep(master match using)
    qui count if _merge != 3
    local unmatched = r(N)
    if (`unmatched') {
        display as error "`label': `unmatched' value(s) on one side only"
        list `keys' name _merge if _merge != 3, noobs
    }
    qui gen double rd = abs(stata - python) / max(1, abs(python))
    qui gen byte bad = (_merge != 3) | (missing(stata) != missing(python)) | (rd > `tol' & rd < .)
    qui count if bad
    local nbad = r(N)
    qui summarize rd, meanonly
    display as txt "`label': " r(N) " values, max rel diff " %9.2e r(max) ", " `nbad' " bad"
    if (`nbad') list `keys' name stata python rd if bad, noobs
    restore
    return scalar nbad = `nbad'
end

*==============================================================================
* P  point estimates
*==============================================================================
tempfile ref mine
import delimited using `"$FIX/mm_r.csv"', clear asdouble stringcols(1 4) numericcols(5)
rename value python
qui save `ref'

tempname pf
postfile `pf' str8 panel int spec byte weighted str24 name double stata using `mine'
foreach p in mm2 mm3 mmcol {
    import delimited using `"$FIX/`p'.csv"', clear asdouble case(preserve)
    local K = cond("`p'" == "mm3", 3, 2)
    local meds M1 M2
    if (`K' == 3) local meds M1 M2 M3
    local specs 0 1 2 3 4 5 6 7 8 9 10
    if ("`p'" == "mmcol") local specs 1 2
    foreach i of local specs {
        foreach w in 0 1 {
            local wt ""
            if (`w') local wt "[pw=wt]"
            qui med2s `wt', outcome(Y) mediator(`meds') absorb(unit time) treatment(D) ///
                `spec`i'' quietly
            _postmm `pf' `p' `i' `w' `K'
        }
    }
}
postclose `pf'

* the collinear pair: S1 - S0 is singular, so its eigenvalue, its t and the
* per-mediator values are rounding noise; check only that b is undefined. The
* unadjusted per-mediator b's are not identified either: missing in both
* (compared below, with everything else).
use `mine', clear
merge 1:1 panel spec weighted name using `ref', keep(master match using) nogen
qui drop if panel == "mmcol" & (inlist(name, "sig_lam", "sig_lam_se", "sig_lam_t") | ///
    regexm(name, "^sig_(s|se|t)[0-9]$"))
preserve
qui keep if panel == "mmcol" & spec == 1 & inlist(name, "pd", "lowsignal", "b1", "b2", "nie")
list panel weighted name stata python, noobs
qui count if name == "pd" & stata != 0
local c1 = r(N)
qui count if name == "lowsignal" & stata != 1
local c2 = r(N)
qui count if inlist(name, "b1", "b2", "nie") & !missing(stata)
local c3 = r(N)
_t "P0 collinear pair: pd = 0, lowsignal = 1, b and NIE missing" (`c1' + `c2' + `c3' == 0)
restore
keep panel spec weighted name stata
tempfile mine2 ref2
qui save `mine2'
use `ref', clear
qui drop if panel == "mmcol" & (inlist(name, "sig_lam", "sig_lam_se", "sig_lam_t") | ///
    regexm(name, "^sig_(s|se|t)[0-9]$"))
qui save `ref2'
_cmpmm `mine2' `ref2' "panel spec weighted" 1e-12 "P point estimates"
_t "P1 every point value equals Python (rel 1e-12)" (r(nbad) == 0)

*==============================================================================
* B  bootstrap replay from Python's fixed cluster draws
*==============================================================================
tempfile bref bmine panel draws
import delimited using `"$FIX/mm_bs_stats.csv"', clear asdouble stringcols(1 3)
rename value python
* Python's draw columns: nie1 = NIE_k; c1_k, S1_jl as above
qui replace name = "nie_k" + substr(name, 4, .) if regexm(name, "^nie[0-9]$")
qui keep if inlist(name, "total", "nie", "nde", "lowsignal", "pd") | ///
    regexm(name, "^(a|b|nie_k|lowsignal)[0-9]$") | regexm(name, "^(c1|c0)_[0-9]$") | ///
    regexm(name, "^(S1|S0)_[0-9][0-9]$")
qui save `bref'
import delimited using `"$FIX/mm_bs_draws.csv"', clear asdouble stringcols(1)
qui save `draws'

tempname bf
postfile `bf' str8 panel int rep str24 name double stata using `bmine'
foreach p in mm2 mm3 {
    local K = cond("`p'" == "mm3", 3, 2)
    local meds M1 M2
    if (`K' == 3) local meds M1 M2 M3
    import delimited using `"$FIX/`p'.csv"', clear asdouble case(preserve)
    qui save `panel', replace
    forvalues r = 1/25 {
        use `draws' if panel == "`p'" & rep == `r', clear
        keep k state
        joinby state using `panel'
        qui egen long bunit = group(k unit)
        qui drop unit
        rename bunit unit
        rename k bcl
        qui med2s, outcome(Y) mediator(`meds') absorb(unit time) treatment(D) ///
            cluster(bcl) quietly
        post `bf' ("`p'") (`r') ("total") (r(total))
        post `bf' ("`p'") (`r') ("nie") (r(dev_nie))
        post `bf' ("`p'") (`r') ("nde") (r(dev_nde))
        post `bf' ("`p'") (`r') ("lowsignal") (r(lowsignal))
        post `bf' ("`p'") (`r') ("pd") (r(pd))
        capture confirm matrix r(S1)
        local hm = !_rc
        tempname S1 S0 c1 c0
        if (`hm') {
            matrix `S1' = r(S1)
            matrix `S0' = r(S0)
            matrix `c1' = r(c1)
            matrix `c0' = r(c0)
        }
        else {
            matrix `S1' = J(`K', `K', .)
            matrix `S0' = J(`K', `K', .)
            matrix `c1' = J(`K', 1, .)
            matrix `c0' = J(`K', 1, .)
        }
        forvalues j = 1/`K' {
            post `bf' ("`p'") (`r') ("a`j'") (r(a_`j'))
            post `bf' ("`p'") (`r') ("b`j'") (r(b_dev_`j'))
            post `bf' ("`p'") (`r') ("nie_k`j'") (r(dev_nie_`j'))
            post `bf' ("`p'") (`r') ("lowsignal`j'") (r(lowsignal_`j'))
            post `bf' ("`p'") (`r') ("c1_`j'") (`c1'[`j', 1])
            post `bf' ("`p'") (`r') ("c0_`j'") (`c0'[`j', 1])
            forvalues l = `j'/`K' {
                post `bf' ("`p'") (`r') ("S1_`j'`l'") (`S1'[`j', `l'])
                post `bf' ("`p'") (`r') ("S0_`j'`l'") (`S0'[`j', `l'])
            }
        }
    }
}
postclose `bf'
_cmpmm `bmine' `bref' "panel rep" 1e-12 "B bootstrap replay"
_t "B1 every replayed draw equals Python (rel 1e-12)" (r(nbad) == 0)

*==============================================================================
* K  _med2s_multi with one mediator = med2s's single-mediator code
*==============================================================================
import delimited using `"$FIX/mm2.csv"', clear asdouble case(preserve)
local kbad 0
foreach i in 0 1 3 4 5 9 {
    foreach w in 0 1 {
        local wt ""
        if (`w') local wt "[pw=wt]"
        qui med2s `wt', outcome(Y) mediator(M1) absorb(unit time) treatment(D) `spec`i'' quietly
        foreach s in total dev_nie dev_nde a b_dev sig_t lowsignal sshare pl_n N ntreat {
            local s1_`s' = r(`s')
        }
        qui _med2s_multi `wt', outcome(Y) mediator(M1) absorb(unit time) treatment(D) `spec`i'' quietly
        local pairs total:total dev_nie:dev_nie dev_nde:dev_nde a:a_1 b_dev:b_dev_1 ///
            sig_t:sig_lam_t sig_t:sig_t_1 lowsignal:lowsignal sshare:sshare_1 pl_n:pl_n N:N ntreat:ntreat
        foreach pr of local pairs {
            gettoken one multi : pr, parse(":")
            local multi = substr("`multi'", 2, .)
            local v1 = `s1_`one''
            local v2 = r(`multi')
            if (missing(`v1') != missing(`v2') | (!missing(`v1') & abs(`v1' - `v2') > 1e-10 * max(1, abs(`v1')))) {
                display as error "  spec `i' w `w': `one' `v1' vs `multi' `v2'"
                local ++kbad
            }
        }
    }
}
_t "K1 one mediator: _med2s_multi = med2s (6 specs x 2, rel 1e-10)" (`kbad' == 0)


*==============================================================================
* C  med2s_ci with several mediators
*==============================================================================
import delimited using `"$FIX/mm3.csv"', clear asdouble case(preserve)
tempfile cdraws
qui med2s, outcome(Y) mediator(M1 M2 M3) absorb(unit time) treatment(D) cluster(state) quietly
local pt_total = r(dev_nde) + r(dev_nie)
foreach s in total dev_nie dev_nde a_1 b_dev_2 dev_nie_3 lowsignal pd sig_lam_t {
    local pt_`s' = r(`s')
}
med2s_ci, outcome(Y) mediator(M1 M2 M3) absorb(unit time) treatment(D) cluster(state) ///
    reps(20) seed(731) dots(0) saving(`cdraws')
local cbad 0
foreach s in total dev_nie dev_nde a_1 b_dev_2 dev_nie_3 lowsignal pd sig_lam_t {
    if (reldif(r(`s'), `pt_`s'') > 1e-12) local ++cbad
}
_t "C1 med2s_ci point values = med2s" (`cbad' == 0)
local ci_lo_b2 = r(b_dev_2_lo)
local ci_hi_nie = r(dev_nie_hi)
local ci_nund = r(nundef)
local ci_nv_b1 = r(b_dev_1_nv)
local ci_bse_a3 = r(a_3_bse)

* rebuild each rep by hand: same seed, same data order, bsample by state,
* each drawn copy of a unit its own unit id and cluster id
tempname hf
tempfile hand
postfile `hf' int rep str12 name double hand using `hand'
set seed 731
forvalues r = 1/20 {
    preserve
        tempvar bsid nu
        bsample, cluster(state) idcluster(`bsid')
        qui egen long `nu' = group(`bsid' unit)
        qui drop unit
        qui rename `nu' unit
        qui drop state
        qui gen long state = `bsid'
        qui med2s, outcome(Y) mediator(M1 M2 M3) absorb(unit time) treatment(D) ///
            cluster(state) lean quietly
        foreach s in total dev_nie dev_nde lowsignal pd a_1 a_2 a_3 b_dev_1 b_dev_2 b_dev_3 ///
            dev_nie_1 dev_nie_2 dev_nie_3 lowsignal_1 lowsignal_2 lowsignal_3 {
            post `hf' (`r') ("`s'") (r(`s'))
        }
        capture confirm matrix r(S1)
        tempname hS1 hc0
        if (!_rc) {
            matrix `hS1' = r(S1)
            matrix `hc0' = r(c0)
            post `hf' (`r') ("S1_23") (`hS1'[2, 3])
            post `hf' (`r') ("c0_3") (`hc0'[3, 1])
        }
    restore
}
postclose `hf'
use `cdraws', clear
_t "C2a saved draws: 20 reps, none failed" (_N == 20 & rc[1] == 0 & rc[20] == 0)
keep rep total dev_nie dev_nde lowsignal pd a_* b_dev_* dev_nie_* lowsignal_* S1_23 c0_3
order rep total
foreach v of varlist total-c0_3 {
    if ("`v'" != "rep") rename `v' v_`v'
}
qui reshape long v_, i(rep) j(name) string
qui rename v_ saved
merge 1:1 rep name using `hand', keep(master match using)
qui count if _merge != 3
local unm = r(N)
qui count if missing(saved) != missing(hand) | (reldif(saved, hand) > 1e-12 & !missing(saved))
local nb = r(N)
display as txt "C2: " _N " values, " `unm' " unmatched, " `nb' " differ"
_t "C2 every saved draw = med2s on the same draw, rebuilt by hand" (`unm' == 0 & `nb' == 0)

use `cdraws', clear
_pctile b_dev_2, p(2.5 97.5)
local p1 = r(r1)
_pctile dev_nie, p(2.5 97.5)
local p2 = r(r2)
qui count if rc == 0 & pd != 1
local nu = r(N)
qui count if !missing(b_dev_1)
local nvb = r(N)
qui summarize a_3
local sda = r(sd)
_t "C3 CIs, SE, valid and undefined counts from the saved draws" ///
    (reldif(`p1', `ci_lo_b2') < 1e-12 & reldif(`p2', `ci_hi_nie') < 1e-12 & ///
     `nu' == `ci_nund' & `nvb' == `ci_nv_b1' & reldif(`sda', `ci_bse_a3') < 1e-12)
_t "C4 the draws file carries K, the mediators and the moments" ///
    ("`: char _dta[med2s_K]'" == "3" & "`: char _dta[med2s_mediator]'" == "M1 M2 M3" & ///
     !missing(S0_33[1]) & !missing(pe_c1_2[1]))

import delimited using `"$FIX/mm2.csv"', clear asdouble case(preserve)
qui med2s [pw=wt], outcome(Y) mediator(M1 M2) absorb(unit time) treatment(D) cluster(state) quietly
local wn = r(dev_nie)
local wb = r(b_dev_2)
qui med2s_ci [pw=wt], outcome(Y) mediator(M1 M2) absorb(unit time) treatment(D) cluster(state) ///
    reps(5) seed(3) dots(0)
_t "C5 weights: med2s_ci point = weighted med2s; reps ran" ///
    (reldif(r(dev_nie), `wn') < 1e-12 & reldif(r(b_dev_2), `wb') < 1e-12 & r(nfail) == 0 & r(nvalid) == 5)


*==============================================================================
* D  med2s_diag with several mediators
*==============================================================================
local dspec0 cluster(state)
local dspec1 cluster(unit)
local dspec2 cluster(state) anticipation(1)
local dspec3 cluster(state) covars(xc)
local dspec4 cluster(state) x(xc)
local dspec5 cluster(state) keepsingletons
local dspec6 cluster(cl_str) antk(3) gap(0 2) k(2 3)
tempfile dmine dref pmine pref
tempname df pfp
postfile `df' str8 panel int spec byte weighted str32 name double stata using `dmine'
postfile `pfp' str8 panel int spec byte weighted int row str8 col double stata using `pmine'
foreach p in mm2 mm3 mmcol mmg {
    import delimited using `"$FIX/`p'.csv"', clear asdouble case(preserve)
    local meds M1 M2
    if ("`p'" == "mm3") local meds M1 M2 M3
    local specs 0 1 2 3 4 5 6
    if (inlist("`p'", "mmcol", "mmg")) local specs 0
    foreach i of local specs {
        foreach w in 0 1 {
            local wt ""
            if (`w') local wt "[pw=wt]"
            qui med2s_diag `wt', outcome(Y) mediator(`meds') absorb(unit time) treatment(D) `dspec`i''
            local sc : r(scalars)
            foreach s of local sc {
                if ("`s'" != "K") post `df' ("`p'") (`i') (`w') ("`s'") (r(`s'))
            }
            tempname PM
            matrix `PM' = r(placebo)
            local cn : colnames `PM'
            forvalues r = 1/`=rowsof(`PM')' {
                local c = 0
                foreach col of local cn {
                    local ++c
                    local pc = subinstr("`col'", "b_", "b", 1)
                    post `pfp' ("`p'") (`i') (`w') (`r') ("`pc'") (`PM'[`r', `c'])
                }
            }
        }
    }
}
postclose `df'
postclose `pfp'
* Stata names -> Python names (per-mediator suffix _k -> Python's k)
use `dmine', clear
qui gen str32 pn = name
foreach rx in "^ant_a_([0-9])$" "^ant_flag_([0-9])$" "^trend_corr_([0-9])$" "^trend_slope_([0-9])$" ///
    "^trend_ref_([0-9])$" "^trend_G_([0-9])$" "^trend_flag_([0-9])$" "^growth_flag_([0-9])$" ///
    "^growth_dir_([0-9])$" "^growth_nde_bcov_([0-9])$" {
    local stem = substr("`rx'", 2, strpos("`rx'", "_(") - 2)
    qui replace pn = "`stem'" + regexs(1) if regexm(name, "`rx'")
}
qui replace pn = "ant_a" + regexs(2) + "_" + regexs(1) if regexm(name, "^ant_a_(se|z|p)_([0-9])$")
qui replace pn = "trend_m" + regexs(2) + "_" + regexs(1) if regexm(name, "^trend_m_(share|f|p|t|q|dfr)_([0-9])$")
qui replace pn = "growth_a" + regexs(2) + "_" + regexs(1) if regexm(name, "^growth_a_(slope|rate|mean|se|z|p)_([0-9])$")
qui replace pn = "growth_b" + regexs(1) + "_se" if regexm(name, "^growth_b_se_([0-9])$")
drop name
rename pn name
qui save `dmine', replace
import delimited using `"$FIX/mm_diag.csv"', clear asdouble stringcols(1 4) numericcols(5)
rename value python
qui save `dref'
_cmpmm `dmine' `dref' "panel spec weighted" 1e-11 "D diagnostics"
_t "D1 every med2s_diag value equals Python (rel 1e-11)" (r(nbad) == 0)
import delimited using `"$FIX/mm_diag_placebo.csv"', clear asdouble stringcols(1 5) numericcols(6)
rename value python
* the collinear pair's joint t is rounding noise
qui drop if panel == "mmcol" & col == "t_lam"
rename col name
qui save `pref'
use `pmine', clear
qui drop if panel == "mmcol" & col == "t_lam"
rename col name
qui save `pmine', replace
_cmpmm `pmine' `pref' "panel spec weighted row" 1e-11 "D placebo grid"
_t "D2 every placebo-grid value equals Python (rel 1e-11)" (r(nbad) == 0)
use `dmine', clear
qui keep if panel == "mmg" & inlist(name, "growth_flag", "growth_flag2", "trend_flag2")
qui count if stata != 1
_t "D3 mmg: the joint-growth and unit-trend flags fire for M2 (weighted or not)" (_N == 6 & r(N) == 0)


*==============================================================================
* S  med2s_sens and med2s_report with several mediators
*==============================================================================
tempfile smine srmine rpmine drw_mm drw_mm2w
tempname sf sr
postfile `sf' str8 run int row str16 col double stata using `smine'
postfile `sr' str8 run str24 name double stata using `srmine'
foreach run in mm mm2w {
    if ("`run'" == "mm") {
        import delimited using `"$FIX/mm3.csv"', clear asdouble case(preserve)
        qui med2s_ci, outcome(Y) mediator(M1 M2 M3) absorb(unit time) treatment(D) ///
            cluster(state) reps(25) seed(731) dots(0) saving(`drw_mm')
        local K 3
    }
    else {
        import delimited using `"$FIX/mm2.csv"', clear asdouble case(preserve)
        qui med2s_ci [pw=wt], outcome(Y) mediator(M1 M2) absorb(unit time) treatment(D) ///
            cluster(state) reps(40) seed(99) dots(0) saving(`drw_mm2w')
        local K 2
    }
    med2s_sens using `drw_`run''
    tempname SM
    matrix `SM' = r(sens)
    local cn : colnames `SM'
    forvalues i = 1/`=rowsof(`SM')' {
        local c = 0
        foreach col of local cn {
            local ++c
            local pc "`col'"
            if (regexm("`col'", "^b_([0-9])$")) local pc = "b" + regexs(1)
            if (regexm("`col'", "^nie_([0-9])$")) local pc = "nie" + regexs(1)
            if (regexm("`col'", "^nie_([0-9])_(lo|hi)$")) local pc = "nie" + regexs(1) + "_" + regexs(2)
            if (regexm("`col'", "^ci_has0_([0-9])$")) local pc = "ci" + regexs(1) + "_has0"
            post `sf' ("`run'") (`i') ("`pc'") (`SM'[`i', `c'])
        }
    }
    foreach s in nie_pe total_pe level lowsignal breakdown_share {
        post `sr' ("`run'") ("`s'") (r(`s'))
    }
    forvalues j = 1/`K' {
        post `sr' ("`run'") ("b`j'_pe") (r(b_pe_`j'))
        post `sr' ("`run'") ("a`j'_pe") (r(a_pe_`j'))
        post `sr' ("`run'") ("breakdown_share`j'") (r(breakdown_share_`j'))
    }
}
postclose `sf'
postclose `sr'
import delimited using `"$FIX/mm_sens_table.csv"', clear asdouble stringcols(1 3) numericcols(4)
rename value python
rename col name
tempfile sref
qui save `sref'
use `smine', clear
rename col name
qui save `smine', replace
_cmpmm `smine' `sref' "run row" 1e-11 "S sensitivity table"
_t "S1 med2s_sens table equals Python on the same draws (rel 1e-11)" (r(nbad) == 0)
import delimited using `"$FIX/mm_sens_r.csv"', clear asdouble stringcols(1 2) numericcols(3)
rename value python
tempfile srref
qui save `srref'
_cmpmm `srmine' `srref' "run" 1e-11 "S sensitivity scalars and breakdowns"
_t "S2 joint and per-mediator breakdown shares equal Python (rel 1e-11)" (r(nbad) == 0)

med2s_report `drw_mm' `drw_mm2w'
tempname RT
matrix `RT' = r(table)
local cn : colnames `RT'
tempname rf
postfile `rf' int row str16 name double stata using `rpmine'
forvalues i = 1/`=rowsof(`RT')' {
    local c = 0
    foreach col of local cn {
        local ++c
        post `rf' (`i') ("`col'") (`RT'[`i', `c'])
    }
}
postclose `rf'
import delimited using `"$FIX/mm_report.csv"', clear asdouble numericcols(1 3) stringcols(2)
rename value python
rename col name
tempfile rpref
qui save `rpref'
_cmpmm `rpmine' `rpref' "row" 1e-11 "S report table"
_t "S3 med2s_report table equals Python (rel 1e-11)" (r(nbad) == 0)
capture med2s_sens using `drw_mm', pi(.2)
_t "S4 pi() refused with several mediators" (_rc == 198)
capture med2s_report `drw_mm', pi(.2)
local r1 = _rc
import delimited using `"$FIX/mm2.csv"', clear asdouble case(preserve)
tempfile one
qui med2s_ci, outcome(Y) mediator(M1) absorb(unit time) treatment(D) cluster(state) reps(5) seed(1) dots(0) saving(`one')
capture med2s_report `drw_mm' `one'
_t "S5 report: pi() refused; one- and several-mediator files not mixed" (`r1' == 198 & _rc == 198)

*==============================================================================
* R  review fixes (2026-12-28)
*==============================================================================
import delimited using `"$FIX/mm2.csv"', clear asdouble case(preserve)
bysort unit (time): gen double xti = xc[1]
qui med2s, outcome(Y) mediator(M1 M2) absorb(unit time) treatment(D) cluster(state) x(xti) adjust(none) quietly
local ok = (r(b_dev_unadj_1) < . & r(b_dev_unadj_2) < . & r(dev_nie) < .)
local ok = `ok' & reldif(r(b_dev_unadj_1), .498039650011779689) < 1e-12
local ok = `ok' & reldif(r(b_dev_unadj_se_1), .0344428406151829972) < 1e-12 & reldif(r(b_dev_unadj_se_2), .0397479012084318018) < 1e-12
local x1 = r(b_dev_unadj_1)
local x2 = r(b_dev_unadj_se_2)
qui med2s, outcome(Y) mediator(M1 M2) absorb(unit time) treatment(D) cluster(state) adjust(none) quietly
local ok = `ok' & reldif(`x1', r(b_dev_unadj_1)) < 1e-12 & reldif(`x2', r(b_dev_unadj_se_2)) < 1e-12
_t "R1 x() constant within unit: omitted, b's not missing; = no x() and = Python (rel 1e-12)" (`ok')

qui med2s, outcome(Y) mediator(M1 M2) absorb(unit time) treatment(D) cluster(state) quietly
local n1 = r(dev_nie)
local l1 = r(sig_lam_t)
qui med2s, outcome(Y) mediator(M1 M2) absorb(unit time) treatment(D) cluster(state) lean quietly
_t "R2 lean, adjust(placebo): unadjusted b skipped, adjusted values unchanged" ///
    (r(b_dev_unadj_1) >= . & r(dev_nie) == `n1' & r(sig_lam_t) == `l1')

tempfile one2
qui med2s_ci, outcome(Y) mediator(M1) absorb(unit time) treatment(D) cluster(state) reps(5) seed(1) dots(0) saving(`one2')
capture med2s_report `one2' "$FIX/no_such_file.dta"
_t "R3 report: a file that will not open fails as with one mediator (r(601))" (_rc == 601)

* displays (read in the log): sigcrit(off), long mediator names
rename (M1 M2) (a_rather_long_mediator_name another_long_mediator_name)
gen double third_mediator_long = a_rather_long_mediator_name + rnormal()
med2s, outcome(Y) mediator(a_rather_long_mediator_name another_long_mediator_name third_mediator_long) absorb(unit time) treatment(D) cluster(state) sigcrit(off)
med2s_ci, outcome(Y) mediator(a_rather_long_mediator_name another_long_mediator_name third_mediator_long) absorb(unit time) treatment(D) cluster(state) reps(10) seed(5) sigcrit(off)

*==============================================================================
* E  refusals
*==============================================================================
import delimited using `"$FIX/mm2.csv"', clear asdouble case(preserve)
capture med2s, outcome(Y) mediator(M1 M2) absorb(unit time) treatment(D) version(levels) quietly
_t "E1 version(levels) refused with two mediators" (_rc == 198)
capture med2s, outcome(Y) mediator(M1 M2) absorb(unit time) treatment(D) minsignal(.3) quietly
_t "E2 minsignal() refused with two mediators" (_rc == 198)
capture med2s, outcome(Y) mediator(M1 M1) absorb(unit time) treatment(D) quietly
_t "E3 repeated mediator refused" (_rc == 198)
capture med2s, outcome(Y) mediator(M1 Y) absorb(unit time) treatment(D) quietly
_t "E4 outcome as a mediator refused" (_rc == 198)

forvalues j = 3/10 {
    qui gen double Z`j' = rnormal()
}
capture med2s, outcome(Y) mediator(M1 M2 Z3 Z4 Z5 Z6 Z7 Z8 Z9 Z10) absorb(unit time) treatment(D) quietly
_t "E5 more than 9 mediators refused" (_rc == 198)

* the displays run (read in the log)
med2s, outcome(Y) mediator(M1 M2) absorb(unit time) treatment(D) cluster(state)
med2s_ci, outcome(Y) mediator(M1 M2) absorb(unit time) treatment(D) cluster(state) reps(10) seed(5)
med2s_diag, outcome(Y) mediator(M1 M2) absorb(unit time) treatment(D) cluster(state)

display as txt _n "test_med2s_multi.do: $T_N checks, $T_FAIL failed"
if ($T_FAIL > 0) exit 9
