*! _med2s_mata 1.1.0  2026-12-28  med2s package
*  1.1.0  (2026-12-28, branch multimed) expects med2s.mata "1.1.0-3" (adds
*         _med2s_mmom(), _med2s_mquad(), _med2s_mjoint() for several mediators).
*  1.1.0  expects med2s.mata "1.1.0-2" (_med2s_fs(), _med2s_att() and
*         _med2s_growthes() take a weight variable; "1.1.0-1", the first
*         1.1.0 build, had _med2s_fs() only and is reloaded).
*  1.0.0  expects med2s.mata "1.0.0-2" (adds _med2s_flag_unid and
*         _med2s_peel_single; _med2s_d4es renamed _med2s_growthes). A session
*         still holding an older med2s Mata, including the first 1.0.0 build,
*         reloads it.
*  dev 4.3  expected med2s.mata 4.3 (the delta-method b term in _med2s_growthes).
*  dev 4.2  expected med2s.mata 4.2 (_med2s_hdfe_S, _med2s_growthes).
*  Makes sure med2s's Mata (med2s.mata) is loaded, at the version this package
*  expects. Called at the top of every med2s program that touches Mata.
*  Calling a Mata function under capture is the check: it fails with r(3499)
*  when the function is undefined. (Do not use `mata which' for this: it is
*  unreliable for session-defined functions.)
program define _med2s_mata
    local want "1.1.0-3"
    local mv ""
    capture mata: st_local("mv", _med2s_mata_ver())
    if (_rc | "`mv'" != "`want'") {
        capture findfile med2s.mata
        if (_rc) {
            display as error "med2s.mata not found on the ado-path; reinstall the med2s package"
            exit 601
        }
        quietly run `"`r(fn)'"'
        capture mata: st_local("mv", _med2s_mata_ver())
        if (_rc | "`mv'" != "`want'") {
            display as error "med2s: loading med2s.mata failed (expected version `want', got `mv')"
            exit 3499
        }
    }
end
