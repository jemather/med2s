# Contributing

Issues and pull requests are welcome at
<https://github.com/jemather/med2s/issues>.

**Reporting a problem.** Please include `which med2s` (the version line), your
Stata version, the exact command, and if possible a small dataset or a
simulated one that reproduces it.

**Changing code.**

- Every program lives in a same-named `.ado` file, so every command autoloads.
  Never `run` an `.ado` file; after replacing files, type `discard`.
- `med2s.mata` is loaded by `_med2s_mata.ado`, which checks its version
  string. When the Mata changes, bump `_med2s_mata_ver()` and the expected
  value in `_med2s_mata.ado` together.
- Every changed file gets a new version stamp and a changelog line in its
  header.
- Run `stata-mp -b do tests/test_med2s.do` before opening a pull request. A
  warning in the test log counts as a failure.
- Code derived from did2s keeps Kyle Butts's copyright notice (see `NOTICE`).
