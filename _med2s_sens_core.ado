*! _med2s_sens_core 1.1.0  2026-12-14  med2s package
*  1.1.0  shows the weight recorded in the draws (_dta[med2s_wtype],
*         _dta[med2s_wexp]); estimates unchanged.
*  1.0.0  first public release; estimates unchanged from dev 4.0 (2026-09-22);
*         only the version shown in the output changed.
*  med2s_sens on the draws already in memory (used by med2s_sens and
*  med2s_report). See med2s_sens.ado for the model.
program define _med2s_sens_core, rclass
    syntax , SRC(string) [SHARE(numlist) PI(numlist >=0 <1) LEVel(real -1) ///
        TOLerance(real 0.0005) NOBREAKdown FORCE]
    local using `src'

    if ("`share'" == "") local share 0 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1
    if ("`pi'" == "")    local pi 0

    foreach v in a total mom_c1 mom_v1 mom_c0 mom_v0 ///
        pe_a pe_total pe_mom_c1 pe_mom_v1 pe_mom_c0 pe_mom_v0 {
        capture confirm numeric variable `v'
        if (_rc) {
            display as error "med2s_sens: `using' has no variable `v'."
            display as error "  Create the file with med2s_ci ..., saving(file) (adjust(placebo), the default)."
            exit 111
        }
    }
    local frev   : char _dta[med2s_rev]
    local fadj   : char _dta[med2s_adjust]
    local fbpath : char _dta[med2s_bpath]
    local freps  : char _dta[med2s_reps]
    local fmed   : char _dta[med2s_mediator]
    local fmins  : char _dta[med2s_minsignal]
    local fsigc  : char _dta[med2s_sigcrit]
    if ("`fmed'" == "") local fmed "(mediator not recorded)"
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

    tempname dc dv bpe ape tpe
    scalar `dc'  = pe_mom_c1[1] - pe_mom_c0[1]
    scalar `dv'  = pe_mom_v1[1] - pe_mom_v0[1]
    scalar `ape' = pe_a[1]
    scalar `tpe' = pe_total[1]
    if (missing(scalar(`dc'), scalar(`dv')) | !(scalar(`dv') > 0)) {
        display as error "med2s_sens: the point-estimate adjusted b-path is undefined (v1 <= v0)"
        exit 459
    }
    scalar `bpe' = scalar(`dc')/scalar(`dv')
    local sshare = 1 - pe_mom_v0[1]/pe_mom_v1[1]
    local lowsig = 0
    capture confirm numeric variable pe_lowsignal
    if (!_rc) local lowsig = (pe_lowsignal[1] == 1)
    local tdpe = .
    capture confirm numeric variable pe_sig_t
    if (!_rc) local tdpe = pe_sig_t[1]

    tempvar bS nie nde
    qui gen double `bS'  = .
    qui gen double `nie' = .
    qui gen double `nde' = .

    display as txt _n "{hline 92}"
    display as txt "med2s_sens 1.1.0 -- sensitivity to treatment-induced M-Y confounding: mediator `fmed'"
    display as txt "  draws: `using' (med2s `frev', `freps' reps, b-path `fbpath', adjust `fadj'), `level'% percentile CIs"
    local fwt : char _dta[med2s_wtype]
    local fwe : char _dta[med2s_wexp]
    if ("`fwt'" != "") display as txt "  weights: [`fwt' `fwe']"
    display as txt "  point estimate: a " as res %8.4f scalar(`ape') as txt "   b_adj " as res %8.4f scalar(`bpe') ///
        as txt "   NIE " as res %8.4f scalar(`ape')*scalar(`bpe') as txt "   total " as res %8.4f scalar(`tpe') ///
        as txt "   signal " as res %5.3f `sshare'
    display as txt "  share = confounding share of the excess M-Y covariance (cov1-cov0); pi = its share of v1-v0"
    display as txt "  pi = 0 (default) is exact if M is causal and conservative if M is partly a proxy."
    if (`lowsig' & c(noisily)) {
        if (`tdpe' < .) {
            local fsigd = cond("`fsigc'" == "", "the cutoff", strofreal(real("`fsigc'"), "%5.3f"))
            display as error "  NOT IDENTIFIED: the low-signal flag fired at the point estimate (t_d " %5.2f `tdpe' " vs `fsigd')."
        }
        else {
            local fminsd = cond("`fmins'" == "", "(not recorded)", strofreal(real("`fmins'"), "%4.2f"))
            display as error "  NOT IDENTIFIED: point estimate flagged low-signal (file from a pre-release build; minsignal `fminsd')."
        }
        display as error "  The grid below is shown for reference only" _c
        if ("`force'" == "") display as error "; no breakdown share is reported (force overrides)."
        else display as error "; breakdown forced."
    }
    display as txt "{hline 92}"
    display as txt %7s "share" %6s "pi" %10s "b_S" %10s "NIE" %10s "lo" %10s "hi" ///
        %10s "NDE" %10s "lo" %10s "hi" %8s "valid"

    tempname SM BD
    local nr = 0
    foreach p of local pi {
        foreach s of local share {
            _med2s_sens_eval, s(`s') p(`p') dcs(`dc') dvs(`dv') bs(`bS') nie(`nie') nde(`nde') lo(`lo') hi(`hi')
            local b_pt   = scalar(`bpe')*(1 - `s')/(1 - `p')
            local nie_pt = scalar(`ape')*`b_pt'
            local nde_pt = scalar(`tpe') - `nie_pt'
            display as txt %7.3f `s' %6.2f `p' as res %10.4f `b_pt' %10.4f `nie_pt' ///
                %10.4f r(nie_lo) %10.4f r(nie_hi) %10.4f `nde_pt' %10.4f r(nde_lo) %10.4f r(nde_hi) ///
                %8.0f r(nv)
            matrix `SM' = nullmat(`SM') \ (`s', `p', `b_pt', `nie_pt', r(nie_lo), r(nie_hi), ///
                `nde_pt', r(nde_lo), r(nde_hi), r(nv), r(inc0))
            local ++nr
        }
        display as txt "{hline 92}"
    }
    matrix colnames `SM' = share pi b_S nie nie_lo nie_hi nde nde_lo nde_hi nvalid ci_has0

    local dobd = ("`nobreakdown'" == "" & (!`lowsig' | "`force'" != ""))
    if ("`nobreakdown'" == "" & !`dobd') {
        foreach p of local pi {
            matrix `BD' = nullmat(`BD') \ (`p', ., 0)
        }
        matrix colnames `BD' = pi share nonmonotone
        return scalar breakdown_share = .
        return matrix breakdown = `BD'
    }
    if (`dobd') {
        foreach p of local pi {
            local bd = .
            local note ""
            _med2s_sens_eval, s(0) p(`p') dcs(`dc') dvs(`dv') bs(`bS') nie(`nie') nde(`nde') lo(`lo') hi(`hi')
            if (r(inc0) >= .) {
                local note "undefined (too few valid draws)"
            }
            else if (r(inc0) == 1) {
                local bd = 0
                local note "the unadjusted-for-confounding CI already includes 0"
            }
            else {
                _med2s_sens_eval, s(1) p(`p') dcs(`dc') dvs(`dv') bs(`bS') nie(`nie') nde(`nde') lo(`lo') hi(`hi')
                if (r(inc0) != 1) {
                    local note "CI excludes 0 even at share 1 (check the draws)"
                }
                else {
                    local a0 = 0
                    local a1 = 1
                    while (`a1' - `a0' > `tolerance') {
                        local m = (`a0' + `a1')/2
                        _med2s_sens_eval, s(`m') p(`p') dcs(`dc') dvs(`dv') bs(`bS') nie(`nie') nde(`nde') lo(`lo') hi(`hi')
                        if (r(inc0) == 1) local a1 = `m'
                        else              local a0 = `m'
                    }
                    local bd = `a1'
                }
            }
            * monotonicity check against the grid
            local nonmono = 0
            if (`bd' < .) {
                forvalues i = 1/`nr' {
                    if (abs(`SM'[`i',2] - `p') < 1e-12 & `SM'[`i',11] < .) {
                        local si = `SM'[`i',1]
                        if (`si' >= 0 & `si' < `bd' - `tolerance' & `SM'[`i',11] == 1) local nonmono = 1
                        if (`si' > `bd' + `tolerance' & `SM'[`i',11] == 0) local nonmono = 1
                    }
                }
            }
            display as txt "  breakdown share (pi " %4.2f `p' "): " as res %6.4f `bd' as txt "  `note'"
            if (`nonmono' & c(noisily)) display as error "  WARNING: CI inclusion of 0 is not monotone in share on the grid; breakdown is not unique."
            matrix `BD' = nullmat(`BD') \ (`p', `bd', `nonmono')
        }
        matrix colnames `BD' = pi share nonmonotone
        display as txt "  Reading: confounding created by treatment would have to account for this share of the"
        display as txt "  treatment-induced M-Y covariance for the `level'% CI of the NIE to include zero."
        display as txt "{hline 92}"
        return scalar breakdown_share = `BD'[1,2]
        return matrix breakdown = `BD'
    }

    return scalar b_pe   = scalar(`bpe')
    return scalar a_pe   = scalar(`ape')
    return scalar nie_pe = scalar(`ape')*scalar(`bpe')
    return scalar total_pe = scalar(`tpe')
    return scalar dc_pe  = scalar(`dc')
    return scalar dv_pe  = scalar(`dv')
    return scalar sshare_pe = `sshare'
    return scalar level  = `level'
    return scalar lowsignal = `lowsig'
    return matrix sens   = `SM'
end


* evaluate one (share, pi) on the draws in memory
program define _med2s_sens_eval, rclass
    syntax , S(real) P(real) DCS(name) DVS(name) BS(varname) NIE(varname) ///
        NDE(varname) LO(real) HI(real)

    qui replace `bs' = (mom_c1 - mom_c0 - `s'*scalar(`dcs')) / ///
        (mom_v1 - mom_v0 - `p'*scalar(`dvs'))
    * missing counts as greater than any number in Stata: test it explicitly
    qui replace `bs' = . if missing(mom_c1, mom_v1, mom_c0, mom_v0, a, total) | ///
        !(mom_v1 > 0) | !((mom_v1 - mom_v0 - `p'*scalar(`dvs')) > 0)
    qui replace `nie' = a*`bs'
    qui replace `nde' = total - `nie'

    qui count if !missing(`nie')
    local nv = r(N)
    local nie_lo = .
    local nie_hi = .
    local nde_lo = .
    local nde_hi = .
    if (`nv' > 1) {
        _pctile `nie', p(`lo' `hi')
        local nie_lo = r(r1)
        local nie_hi = r(r2)
        _pctile `nde', p(`lo' `hi')
        local nde_lo = r(r1)
        local nde_hi = r(r2)
    }
    local inc0 = .
    if (`nie_lo' < . & `nie_hi' < .) local inc0 = (`nie_lo' <= 0 & `nie_hi' >= 0)
    return scalar nv     = `nv'
    return scalar nie_lo = `nie_lo'
    return scalar nie_hi = `nie_hi'
    return scalar nde_lo = `nde_lo'
    return scalar nde_hi = `nde_hi'
    return scalar inc0   = `inc0'
end
