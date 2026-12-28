*! _med2s_msens 1.1.0  2026-12-28  med2s package
*  1.1.0  (2026-12-28, review) per-mediator breakdown: the whole .01 grid is
*         scanned and nonmonotone computed (it was always 0: now 1
*         when the CI excludes 0 again on the point estimate's side); the point-
*         estimate check uses the estimator's rule with its 1e-10 floor.
*  1.1.0  (2026-12-28) header: the title no longer runs into "Replications" (the
*         Mediators line lists them).
*  1.1.0  (2026-12-28, branch multimed) new. med2s_sens with two or more
*         mediators, on the draws in memory (med2s_ci ..., saving() with
*         several mediators); used by med2s_sens and med2s_report. Ported from
*         med2s-py's med2s_multi_sens (prototype; design note section 18.1,
*         Ted's decisions 2026-12-27: a covariance share per mediator, pi = 0
*         only).
*
*  MODEL (med2s_sens's, in vectors; pi = 0: every mediator causal)
*      b(share) = (S1 - S0)^-1 (c1 - c0 - kappa),  kappa_k = share_k (c1 - c0)_k,pe
*  kappa is held fixed in absolute terms across the draws, as for one
*  mediator. A draw has a b only when S1 - S0 is positive definite and every
*  v1_k > 0 (Mata _med2s_msens_eval).
*  TABLE along a common share (every share_k equal): b_k, NIE_k, NIE, NDE at
*  the point estimate; percentile CIs of NIE, NDE and each NIE_k.
*  BREAKDOWN  joint: the smallest common share at which the NIE CI contains 0
*  (bisection on [0, 1]); per mediator k: the smallest share_k (others 0) at
*  which NIE_k's CI contains 0. With correlated mediators b_k can cross 0 and
*  come back, so that search scans [0, 1] in steps of .01 and bisects the
*  first bracket (a range narrower than .01 can be missed); nonmonotone = 1
*  when the CI excludes 0 again, on the point estimate's side, at a scanned
*  share above it (on the other side: the estimate crossed 0, not flagged).
*  r(): matrix sens (share nie nie_lo nie_hi nde nde_lo nde_hi nvalid ci_has0,
*  then per k: b_k nie_k nie_k_lo nie_k_hi ci_has0_k), matrix breakdown (one
*  row joint, one per mediator: share nonmonotone), breakdown_share,
*  breakdown_share_k, nie_pe total_pe b_pe_k a_pe_k level lowsignal K
program define _med2s_msens, rclass
    syntax , SRC(string) [SHARE(numlist) PI(numlist) LEVel(real -1) ///
        TOLerance(real 0.0005) NOBREAKdown FORCE]
    local using `src'
    local K : char _dta[med2s_K]
    local K = real("`K'")
    if ("`share'" == "") local share 0 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1
    foreach p of local pi {
        if (`p' != 0) {
            display as error "med2s_sens: pi() is available with one mediator only (several mediators: pi = 0)"
            exit 198
        }
    }
    local need total pe_total
    forvalues j = 1/`K' {
        local need `need' a_`j' c1_`j' c0_`j' pe_a_`j' pe_c1_`j' pe_c0_`j'
        forvalues l = `j'/`K' {
            local need `need' S1_`j'`l' S0_`j'`l' pe_S1_`j'`l' pe_S0_`j'`l'
        }
    }
    foreach v of local need {
        capture confirm numeric variable `v'
        if (_rc) {
            display as error "med2s_sens: `using' has no variable `v'."
            display as error "  Create the file with med2s_ci ..., saving(file) (adjust(placebo), the default)."
            exit 111
        }
    }
    local fadj : char _dta[med2s_adjust]
    local freps : char _dta[med2s_reps]
    local fmed : char _dta[med2s_mediator]
    if ("`fadj'" != "placebo") {
        display as error "med2s_sens: draws were not produced with adjust(placebo) (file says: `fadj')"
        exit 459
    }
    if (`level' < 0) {
        local flev : char _dta[med2s_level]
        local level = cond("`flev'" == "", 95, real("`flev'"))
    }
    local lo = (100 - `level')/2
    local hi = 100 - `lo'

    *-> point-estimate moments
    tempname dV dc ape bpe kap bpt
    matrix `dV' = J(`K', `K', .)
    matrix `dc' = J(`K', 1, .)
    matrix `ape' = J(`K', 1, .)
    forvalues j = 1/`K' {
        matrix `dc'[`j', 1] = pe_c1_`j'[1] - pe_c0_`j'[1]
        matrix `ape'[`j', 1] = pe_a_`j'[1]
        forvalues l = `j'/`K' {
            matrix `dV'[`j', `l'] = pe_S1_`j'`l'[1] - pe_S0_`j'`l'[1]
            matrix `dV'[`l', `j'] = `dV'[`j', `l']
        }
    }
    local tpe = pe_total[1]
    *   the estimator's positive-definite rule, with its 1e-10 floor
    mata: st_local("pdpe", strofreal(!hasmissing(st_matrix("`dV'"))))
    if (`pdpe') {
        mata: st_local("lmin", strofreal(min(symeigenvalues((st_matrix("`dV'") + st_matrix("`dV'")') / 2)), "%21x"))
        mata: st_local("lmax", strofreal(max(symeigenvalues((st_matrix("`dV'") + st_matrix("`dV'")') / 2)), "%21x"))
        local pdpe = (`lmin' > 0 & `lmin' > 1e-10 * max(`lmax', 0))
    }
    if (!`pdpe') {
        display as error "med2s_sens: the point-estimate b is undefined (S1 - S0 not positive definite)"
        exit 459
    }
    mata: st_matrix("`bpe'", lusolve(st_matrix("`dV'"), st_matrix("`dc'")))
    local lowsig = 0
    capture confirm numeric variable pe_lowsignal
    if (!_rc) local lowsig = (pe_lowsignal[1] == 1)
    local tpt = .
    capture confirm numeric variable pe_sig_lam_t
    if (!_rc) local tpt = pe_sig_lam_t[1]

    tempvar vnie vnde
    qui gen double `vnie' = .
    qui gen double `vnde' = .
    local outv `vnie' `vnde'
    forvalues j = 1/`K' {
        tempvar vk`j'
        qui gen double `vk`j'' = .
        local outv `outv' `vk`j''
    }

    local fwt : char _dta[med2s_wtype]
    display as txt _n "Sensitivity to treatment-induced confounding" _col(49) "Replications" _col(67) "= " as res %10.0fc real("`freps'")
    display as txt "Mediators: " as res "`fmed'" _c
    if ("`fwt'" != "") display as txt _col(49) "Weights" _col(67) "= " as res %10s "`fwt'"
    else display ""
    display as txt "Draws:     " as res abbrev(`"`using'"', 36) as txt _col(49) "pi" _col(67) "= " as res %10.0f 0
    if (`lowsig' & c(noisily)) {
        local why = cond(`tpt' < ., "joint t = " + strtrim(string(`tpt', "%5.2f")), "flagged low-signal")
        display as error "Not identified at the point estimate (`why'): grid for reference only" _c
        if ("`force'" == "") display as error "; no breakdown."
        else display as error "; breakdown forced."
    }
    local cih "[`level'% CI]"
    display as txt "{hline 12}{c TT}{hline 65}"
    display as txt %6s "share" _col(13) "{c |}" %9s "NIE" %18s "`cih'" %9s "NDE" %18s "`cih'"
    display as txt "{hline 12}{c +}{hline 65}"
    tempname SM BD
    local nr = 0
    local nvmin = _N
    foreach s of local share {
        matrix `kap' = `s' * `dc'
        _med2s_msens_at, k(`K') kap(`kap') outv(`outv') lo(`lo') hi(`hi')
        matrix `bpt' = (1 - `s') * `bpe'
        local nie_pt = 0
        local rowk ""
        forvalues j = 1/`K' {
            local nk = `ape'[`j', 1] * `bpt'[`j', 1]
            local nie_pt = `nie_pt' + `nk'
            local rowk `rowk', `bpt'[`j', 1], `nk', r(lo_`j'), r(hi_`j'), r(inc0_`j')
        }
        local nde_pt = `tpe' - `nie_pt'
        display as txt %6.2f `s' _col(13) "{c |}" as res " " %8.0g `nie_pt' ///
            " " %8.0g r(nie_lo) " " %8.0g r(nie_hi) " " %8.0g `nde_pt' " " %8.0g r(nde_lo) " " %8.0g r(nde_hi)
        if (r(nv) < `nvmin') local nvmin = r(nv)
        matrix `SM' = nullmat(`SM') \ (`s', `nie_pt', r(nie_lo), r(nie_hi), ///
            `nde_pt', r(nde_lo), r(nde_hi), r(nv), r(inc0) `rowk')
        local ++nr
    }
    display as txt "{hline 12}{c BT}{hline 65}"
    if (`nvmin' < _N) display as txt "CIs use the reps where b is defined (fewest: " as res `nvmin' as txt " of " as res _N as txt ")."
    local cn share nie nie_lo nie_hi nde nde_lo nde_hi nvalid ci_has0
    forvalues j = 1/`K' {
        local cn `cn' b_`j' nie_`j' nie_`j'_lo nie_`j'_hi ci_has0_`j'
    }
    matrix colnames `SM' = `cn'

    local dobd = ("`nobreakdown'" == "" & (!`lowsig' | "`force'" != ""))
    local breakdown_share = .
    forvalues j = 1/`K' {
        local breakdown_share_`j' = .
    }
    if (`dobd') {
        *-> joint: common share, bisection (as one mediator)
        local bd = .
        local note ""
        _med2s_msens_kap, k(`K') dc(`dc') s(0) j(0) kap(`kap')
        _med2s_msens_at, k(`K') kap(`kap') outv(`outv') lo(`lo') hi(`hi')
        if (r(inc0) >= .) local note "undefined (too few valid draws)"
        else if (r(inc0) == 1) {
            local bd = 0
            local note "the unadjusted-for-confounding CI already includes 0"
        }
        else {
            _med2s_msens_kap, k(`K') dc(`dc') s(1) j(0) kap(`kap')
            _med2s_msens_at, k(`K') kap(`kap') outv(`outv') lo(`lo') hi(`hi')
            if (r(inc0) != 1) local note "CI excludes 0 even at share 1 (check the draws)"
            else {
                local a0 = 0
                local a1 = 1
                while (`a1' - `a0' > `tolerance') {
                    local m = (`a0' + `a1')/2
                    _med2s_msens_kap, k(`K') dc(`dc') s(`m') j(0) kap(`kap')
                    _med2s_msens_at, k(`K') kap(`kap') outv(`outv') lo(`lo') hi(`hi')
                    if (r(inc0) == 1) local a1 = `m'
                    else              local a0 = `m'
                }
                local bd = `a1'
            }
        }
        local nonmono = 0
        if (`bd' < .) {
            forvalues i = 1/`nr' {
                if (`SM'[`i', 9] < .) {
                    local si = `SM'[`i', 1]
                    if (`si' >= 0 & `si' < `bd' - `tolerance' & `SM'[`i', 9] == 1) local nonmono = 1
                    if (`si' > `bd' + `tolerance' & `SM'[`i', 9] == 0) local nonmono = 1
                }
            }
        }
        local breakdown_share = `bd'
        matrix `BD' = (`bd', `nonmono')
        display as txt "Breakdown share, joint NIE (common share): " as res %6.4f `bd' _c
        if ("`note'" != "") display as txt " (`note')"
        else display ""
        if (`nonmono' & c(noisily)) display as error "Warning: CI inclusion of 0 is not monotone in share; breakdown not unique."

        *-> per mediator: share_k alone, scan [0, 1] by .01, bisect the first bracket
        *   The whole grid is scanned: nonmonotone = 1 when, above the first
        *   bracket, the CI excludes 0 again on the point estimate's side
        *   (excluding it on the other side is the estimate crossing 0, which
        *   is expected past the breakdown). Missing values matter only before
        *   the first bracket (as med2s-py r3).
        forvalues j = 1/`K' {
            local bd = .
            local nmk = 0
            local first = .
            local undef = 0
            local sign0 = sign(`ape'[`j', 1] * `bpe'[`j', 1])
            forvalues g = 0/100 {
                local s = `g'/100
                _med2s_msens_kap, k(`K') dc(`dc') s(`s') j(`j') kap(`kap')
                _med2s_msens_at, k(`K') kap(`kap') outv(`outv') lo(`lo') hi(`hi')
                local v = r(inc0_`j')
                if (`first' >= .) {
                    if (`v' >= .) local undef = 1
                    else if (`v' == 1) local first = `g'
                }
                else if (`v' == 0 & `sign0' != 0) {
                    if ((`sign0' > 0 & r(lo_`j') > 0) | (`sign0' < 0 & r(hi_`j') < 0)) local nmk = 1
                }
            }
            if (`undef') {
                local note "undefined (too few valid draws)"
                local nmk = 0
            }
            else if (`first' >= .) local note "CI excludes 0 for every share in [0, 1]"
            else if (`first' == 0) {
                local bd = 0
                local note "the unadjusted-for-confounding CI already includes 0"
            }
            else {
                local a0 = (`first' - 1)/100
                local a1 = `first'/100
                while (`a1' - `a0' > `tolerance') {
                    local m = (`a0' + `a1')/2
                    _med2s_msens_kap, k(`K') dc(`dc') s(`m') j(`j') kap(`kap')
                    _med2s_msens_at, k(`K') kap(`kap') outv(`outv') lo(`lo') hi(`hi')
                    if (r(inc0_`j') == 1) local a1 = `m'
                    else                  local a0 = `m'
                }
                local bd = `a1'
                local note ""
            }
            local breakdown_share_`j' = `bd'
            matrix `BD' = `BD' \ (`bd', `nmk')
            local m : word `j' of `fmed'
            display as txt "Breakdown share, NIE of " abbrev("`m'", 20) " (its share; others 0): " as res %6.4f `bd' _c
            if ("`note'" != "") display as txt " (`note')"
            else display ""
            if (`nmk' & c(noisily)) display as error "Warning: NIE CI of " abbrev("`m'", 12) " excludes 0 again on its side; breakdown not unique."
        }
        local rn joint
        forvalues j = 1/`K' {
            local rn `rn' `: word `j' of `fmed''
        }
        matrix colnames `BD' = share nonmonotone
        capture matrix rownames `BD' = `rn'
        return matrix breakdown = `BD'
    }
    return scalar breakdown_share = `breakdown_share'
    forvalues j = 1/`K' {
        return scalar breakdown_share_`j' = `breakdown_share_`j''
        return scalar b_pe_`j' = `bpe'[`j', 1]
        return scalar a_pe_`j' = `ape'[`j', 1]
    }
    local niepe = 0
    forvalues j = 1/`K' {
        local niepe = `niepe' + `ape'[`j', 1] * `bpe'[`j', 1]
    }
    return scalar nie_pe   = `niepe'
    return scalar total_pe = `tpe'
    return scalar level    = `level'
    return scalar lowsignal = `lowsig'
    return scalar K        = `K'
    return matrix sens     = `SM'
end

* kappa for share s: every mediator (j = 0) or mediator j alone
program define _med2s_msens_kap
    syntax , K(integer) DC(name) S(real) J(integer) KAP(name)
    matrix `kap' = J(`k', 1, 0)
    forvalues i = 1/`k' {
        if (`j' == 0 | `i' == `j') matrix `kap'[`i', 1] = `s' * `dc'[`i', 1]
    }
end

* percentile CIs of NIE, NDE and each NIE_k at one kappa (draws in memory)
program define _med2s_msens_at, rclass
    syntax , K(integer) KAP(name) OUTV(string) LO(real) HI(real)
    mata: _med2s_msens_eval(`k', "`kap'", "`outv'")
    gettoken vnie rest : outv
    gettoken vnde rest : rest
    qui count if !missing(`vnie')
    local nv = r(N)
    foreach q in nie_lo nie_hi nde_lo nde_hi inc0 {
        local `q' = .
    }
    forvalues j = 1/`k' {
        local lo_`j' = .
        local hi_`j' = .
        local inc0_`j' = .
    }
    if (`nv' > 1) {
        _pctile `vnie', p(`lo' `hi')
        local nie_lo = r(r1)
        local nie_hi = r(r2)
        _pctile `vnde', p(`lo' `hi')
        local nde_lo = r(r1)
        local nde_hi = r(r2)
        local inc0 = (`nie_lo' <= 0 & `nie_hi' >= 0)
        forvalues j = 1/`k' {
            local vk : word `j' of `rest'
            _pctile `vk', p(`lo' `hi')
            local lo_`j' = r(r1)
            local hi_`j' = r(r2)
            local inc0_`j' = (`lo_`j'' <= 0 & `hi_`j'' >= 0)
        }
    }
    return scalar nv = `nv'
    foreach q in nie_lo nie_hi nde_lo nde_hi inc0 {
        return scalar `q' = ``q''
    }
    forvalues j = 1/`k' {
        return scalar lo_`j' = `lo_`j''
        return scalar hi_`j' = `hi_`j''
        return scalar inc0_`j' = `inc0_`j''
    }
end
