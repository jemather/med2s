*! med2s_bs 1.1.0  2026-12-16  med2s package
*  1.1.0  (2026-12-16) returns r(rc), med2s's return code in the replicate (0 = ran), so
*         med2s_ci can tell a failed rep from one whose b-path is undefined.
*  1.1.0  (2026-12-14) [pweight|aweight] passed through to med2s; each resampled row keeps
*         its weight.
*  1.0.0  first public release; passes keepsingletons through to med2s.
*  dev 4.1.1  a string cluster id is relabelled too (4.0 kept it, so resampled
*         copies of one cluster shared an id in the per-rep signal SE).
*  One cluster-bootstrap replicate for med2s_ci's simulate: resample clusters
*  with replacement, give each resampled copy of a unit its own unit id (and
*  cluster id), and re-run the WHOLE pipeline (both first stages, placebo
*  first stages, moments). Passes lean by default (nolean turns it off).
program define med2s_bs, rclass
    syntax [if] [pweight aweight], OUTcome(varname numeric) MEDiator(varname numeric) ///
        ABSorb(varlist numeric) TREATment(varname) CLUSTER(varname) ///
        [X(varlist numeric) VERSION(string) UNITvar(varname numeric) ///
         TIMEvar(varname numeric) ADJUST(string) ADJGAP(integer 1) ADJK(integer 3) ///
         MINSIGNAL(real 0) SIGCRIT(string) COVars(varlist fv) COVARSM(varlist fv) ///
         NOLEAN ANTicipation(integer 0) KEEPSINGletons]

    tokenize `absorb'
    if ("`unitvar'" == "") local unitvar `1'
    local tvopt ""
    if ("`timevar'" != "") local tvopt timevar(`timevar')
    local leanpass = cond("`nolean'" == "", "lean", "")
    local bsstats total a b_dev b_lev dev_nde dev_nie lev_nde lev_nie ///
        b_dev_unadj dev_nie_unadj sshare lowsignal mom_c1 mom_v1 mom_c0 mom_v0

    marksample touse
    local ok = 0
    preserve
        qui keep if `touse'
        tempvar bsid
        bsample, cluster(`cluster') idcluster(`bsid')
        _med2s_bsrelabel, bsid(`bsid') unitvar(`unitvar') cluster(`cluster')
        local wpass ""
        if ("`weight'" != "") local wpass "[`weight'`exp']"
        capture med2s `wpass', outcome(`outcome') mediator(`mediator') ///
            absorb(`absorb') treatment(`treatment') cluster(`cluster') ///
            x(`x') version(`version') unitvar(`unitvar') `tvopt' ///
            adjust(`adjust') adjgap(`adjgap') adjk(`adjk') minsignal(`minsignal') ///
            sigcrit(`sigcrit') covars(`covars') covarsm(`covarsm') ///
            anticipation(`anticipation') `leanpass' `keepsingletons' quietly
        local brc = _rc
        if (_rc == 0) {
            local ok = 1
            foreach s of local bsstats {
                local S_`s' = r(`s')
            }
        }
    restore
    return scalar rc = `brc'
    if (`ok') {
        foreach s of local bsstats {
            return scalar `s' = `S_`s''
        }
    }
end

* Each resampled copy of a unit gets its own unit id (and cluster id), so duplicates are distinct FE levels and distinct units.
program define _med2s_bsrelabel
    syntax , BSID(varname) UNITvar(name) [CLUSTER(name)]
    tempvar newu
    qui egen long `newu' = group(`bsid' `unitvar')
    qui drop `unitvar'
    qui rename `newu' `unitvar'
    if ("`cluster'" != "" & "`cluster'" != "`unitvar'") {
        qui drop `cluster'
        qui gen long `cluster' = `bsid'
    }
end
