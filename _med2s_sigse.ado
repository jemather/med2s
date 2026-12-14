*! _med2s_sigse 1.1.0  2026-12-14  med2s package
*  1.1.0  wvar(): weighted. v1 = sum w r1^2/df1 (df1, df0 the weighted df
*         from _med2s_pmom), influence w (r^2 - m)/df with m the weighted
*         mean of r^2; identical to 1.0.0 at w = 1.
*  1.0.0  first public release; no code change from dev 4.0 (2026-09-22).
*  Cluster-robust SE of d = v1 - v0 for the signal test (unchanged from
*  med2s.do r3.8). v1 = sum_{rows1} r1^2/df1, v0 = sum_{rows0} r0^2/df0.
*  Influence of each row on d:
*     rows1:  (r1^2 - m1)/df1        rows0:  -(r0^2 - m0)/df0
*  with m1, m0 the plain means of r^2, so the influences sum to zero.
*  Summed within clusters, se = sqrt(G/(G-1) sum_g z_g^2), G = clusters with
*  at least one contributing row. First-stage estimation error is ignored:
*  M6 found the SE 2.5% low at ~136 clusters and M7 10.5% low at ~34 (bootstrap
*  ratio 0.895), at parity
*  from ~700. Returns se, G, d.
program define _med2s_sigse, rclass sortpreserve
    syntax , R1(varname numeric) R0(varname numeric) ROWS1(varname) ROWS0(varname) ///
        DF1(real) DF0(real) CLVAR(varname) [WVAR(varname numeric)]

    local se = .
    local G  = .
    local d  = .
    tempvar e1 e0 zi zg nz gt ww
    if ("`wvar'" != "") qui gen double `ww' = `wvar'
    else qui gen double `ww' = 1
    qui gen double `e1' = `r1'^2 if `rows1' & !missing(`r1')
    qui gen double `e0' = `r0'^2 if `rows0' & !missing(`r0')
    qui replace `e1' = . if missing(`ww')
    qui replace `e0' = . if missing(`ww')
    tempvar we sw
    foreach k in 1 0 {
        if ("`wvar'" == "") {
            * unweighted: the 1.0.0 arithmetic, bit for bit
            qui summarize `e`k'', meanonly
            local n`k' = r(N)
            local m`k' = r(mean)
            local s`k' = r(sum)
            continue
        }
        capture drop `we'
        capture drop `sw'
        qui gen double `we' = `ww'*`e`k''
        qui gen double `sw' = `ww' if !missing(`e`k'')
        qui summarize `we', meanonly
        local n`k' = r(N)
        local s`k' = r(sum)
        qui summarize `sw', meanonly
        local m`k' = `s`k''/r(sum)
    }
    if (`n1' > 0 & `n0' > 0 & `df1' > 0 & `df0' > 0 & `df1' < . & `df0' < .) {
        local d = `s1'/`df1' - `s0'/`df0'
        local wm ""
        if ("`wvar'" != "") local wm "`ww'*"
        qui gen double `zi' = `wm'(`e1' - `m1')/`df1' if !missing(`e1')
        qui replace `zi' = -`wm'(`e0' - `m0')/`df0' if !missing(`e0')
        qui by `clvar', sort: egen double `zg' = total(`zi')
        qui by `clvar': egen long `nz' = total(!missing(`zi'))
        qui by `clvar': gen byte `gt' = (_n == 1) & `nz' > 0
        qui count if `gt'
        local G = r(N)
        if (`G' > 1) {
            tempvar zg2
            qui gen double `zg2' = `zg'^2 if `gt'
            qui summarize `zg2', meanonly
            local se = sqrt(`G'/(`G' - 1) * r(sum))
        }
    }
    return scalar se = `se'
    return scalar G  = `G'
    return scalar d  = `d'
end
