*! _med2s_parsesig 1.0.0  2026-11-30  med2s package
*  1.0.0  first public release; no code change from dev 4.0 (2026-09-22).
*  Parse sigcrit(): empty -> 1.645; . / off / none -> missing (t-rule off);
*  otherwise the number given. Returns r(c).
program define _med2s_parsesig, rclass
    args v
    local v = strtrim(`"`v'"')
    if (`"`v'"' == "") {
        return scalar c = 1.645
        exit
    }
    if (inlist(lower(`"`v'"'), ".", "off", "none")) {
        return scalar c = .
        exit
    }
    capture confirm number `v'
    if (_rc) {
        display as error "sigcrit() must be a number, or off"
        exit 198
    }
    return scalar c = `v'
end
