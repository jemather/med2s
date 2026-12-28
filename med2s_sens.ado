*! med2s_sens 1.1.0  2026-12-28  med2s package
*  1.1.0  (2026-12-28, branch multimed) a draws file from med2s_ci with two or
*         more mediators (_dta[med2s_K] > 1) goes to _med2s_msens (pi = 0
*         only). One mediator: unchanged.
*  1.0.0  first public release; no code change from dev 4.0 (2026-09-22).
*
* Sensitivity analysis for treatment-induced M-Y confounding in the
* placebo-moment estimator. Post-estimation only, from the draws file written
* by  med2s_ci ..., saving(file)  (adjust(placebo), the default). Nothing is
* refit. Numerically unchanged from med2s_sens.do r2.1 (validated at 1,000
* panels per regime: share alone .964 NIE coverage in the standard regime,
* share + pi .957 in the proxy regime). 4.0: split into ado files; the
* not-identified message reads the t_d flag.
*
* MODEL
*   Treated rows:  uM = S + N + C_M      uY = b_S S + b_N N + C_Y + e
*   Placebo rows:  uM = N                uY = b_N N + e
*   C is created by treatment, uncorrelated with S and N; kappa = cov(C_M, C_Y),
*   nu = var(C_M):  b_S = (cov1 - cov0 - kappa) / (v1 - v0 - nu).
*   share = kappa/(cov1-cov0)_pe, pi = nu/(v1-v0)_pe, held fixed across draws.
*   pi = 0 (default) is exact if M is causal (standard regime) and
*   conservative if M is partly a non-transmitting proxy: |NIE| understated by
*   (1 - pi), sign and breakdown share unchanged.
*   BREAKDOWN: smallest share >= 0 at which the NIE percentile CI includes 0.
*
*   med2s_sens using file [, share(numlist) pi(numlist) level(#) tolerance(#)
*                            nobreakdown force]
*   r(): matrix sens (share pi b_S nie nie_lo nie_hi nde nde_lo nde_hi nvalid
*        ci_has0), matrix breakdown (pi share nonmonotone), breakdown_share,
*        b_pe a_pe nie_pe total_pe dc_pe dv_pe sshare_pe level lowsignal
*------------------------------------------------------------------------------
program define med2s_sens, rclass
    syntax using/ [, *]
    preserve
    qui use `"`using'"', clear
    local K : char _dta[med2s_K]
    if ("`K'" != "" & "`K'" != "1") _med2s_msens, src(`"`using'"') `options'
    else _med2s_sens_core, src(`"`using'"') `options'
    return add
    restore
end
