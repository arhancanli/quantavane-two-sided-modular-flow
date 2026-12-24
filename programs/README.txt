Two small programs. The proofs in the paper do not depend on them.
  check_trace.py     hemisphere of dS_3 and dS_4, sum over angular momenta, floating point (numpy, scipy; some seconds)
  check_algebra.py   identities of Sections 3 and 7 for small matrices, partly in exact rational numbers (numpy; under one second)
Each prints its values, tests with "ok" or "PROBLEM", and one last line that begins with RESULT. Tests with the name "control" are
wrong statements on purpose; a control that does not fail counts as a problem.
  ./run_and_check.sh python3 check_trace.py
succeeds only if there is exactly one RESULT line and it is "RESULT ALL CHECKS PASSED".
