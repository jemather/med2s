*------------------------------------------------------------------------------
* make_example.do  --  med2s 1.0.0: writes med2s_example.csv (r2, 2026-11-30)
*   r2  writes a CSV with m and y at 6 decimals, so Stata, Python and R read
*       identical values (the same file ships with all three packages).
*
* A simulated panel with a known mediation mechanism. 40 states with 5 units
* each (200 units), observed 2010-2021. Treatment is assigned by state: 30
* states adopt between 2014 and 2018 and stay treated; 10 never adopt.
*
*   m = aM_i + lamM_t + eM + S,         S = d (1 + eta)   treatment-induced shift
*   y = aY_i + lamY_t + .5 d + .8 S + .2 eM + e
*
* True effects on treated rows: a = 1, b = .8, NIE = .8, NDE = .5, Total = 1.3.
* The mediator's ordinary variation eM relates to y with slope .2, not .8, so
* the unadjusted within b-path is pulled toward .2; adjust(placebo) removes it.
*------------------------------------------------------------------------------
clear
set seed 20261130
set obs 40
gen int state = _n
gen int adopt = cond(state <= 30, 2014 + mod(state, 5), .)
expand 5
bysort state: gen int unit = (state - 1) * 5 + _n
sort unit
gen double aM = rnormal()
gen double aY = rnormal() + .5 * aM
expand 12
bysort unit: gen int year = 2009 + _n
gen byte d = !missing(adopt) & year >= adopt
sort year unit
by year: gen double lamM = rnormal() if _n == 1
by year: replace lamM = lamM[1]
by year: gen double lamY = rnormal() if _n == 1
by year: replace lamY = lamY[1]
sort unit year
gen double eM = rnormal()
gen double S  = d * (1 + rnormal())
gen double m  = aM + lamM + eM + S
gen double y  = aY + lamY + .5 * d + .8 * S + .2 * eM + rnormal()
keep state unit year d m y
order state unit year d m y
format m y %10.6f
export delimited state unit year d m y using med2s_example.csv, datafmt replace
