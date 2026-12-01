# Install

## Stata

Stata 16 or later. From GitHub:

```stata
net install med2s, from("https://raw.githubusercontent.com/jemather/med2s/main/") replace
```

The example data and do-files are ancillary files; copy them to the current
directory with

```stata
net get med2s, from("https://raw.githubusercontent.com/jemather/med2s/main/")
```

Every command autoloads, and the Mata code loads itself on first use.
`did2s` is not required. After replacing files by hand, type `discard`.
Check the install with `which med2s`, which prints the version line
(`*! med2s 1.0.0`).

## Python

Python 3.10 or later; numpy, scipy and pandas. From GitHub:

```bash
pip install "git+https://github.com/jemather/med2s-py"
```

## R

R 4.1 or later. fixest is suggested (it is the default first-stage engine
when installed) but not required. From GitHub:

```r
remotes::install_github("jemather/med2s-r")
```

## Example data

`med2s_example.csv` ships with all three packages: `net get med2s` in Stata,
`examples/` in the Python repository, and
`system.file("extdata", "med2s_example.csv", package = "med2s")` in R.
