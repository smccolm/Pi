# One-second cutoff benchmark

Each formula has exactly one second of wall time. An initialized Windows child process computes successive approximations and publishes complete dyadic numbers to its parent. The controller timestamps each completed receive using the shared performance-counter clock. At 1,000 ms the watchdog terminates the child, including in-flight native work. Only its last complete report received by that boundary counts. Trials with no publication score zero.

The ranking uses the most consecutive correct fractional digits of pi observed in three independent trials per entry. It also gives the median, minimum, all three scores, last-publication times, and observed CPU use. CPU seconds and kernel termination latency are recorded independently of the acceptance boundary. Late messages are discarded. Exact mantissas, exponents and checkpoint ledgers remain in the per-entry JSON files.

## Windows results

- `cutoff_results/One_Second_Results.csv` contains the ranking.
- `cutoff_results/One_Second_Trials.csv` contains each scored window.
- `cutoff_results/all_results.json` contains the scored metadata, checkpoint times and separate hard-cutoff pilots.
- `cutoff_results/PI-*.json` retain the exact final numerical outputs.
- `cutoff_results/audit.json` records certificate hashes and checks of the first mismatch, process termination and serial windows.
- `local_results/` contains the earlier finite-batch throughput calibration on this PC. The hard-cutoff runner uses its backend, workload and worker settings. Earlier cloud digit-target measurements live in the separate project-level `results/` directory.

## Reproduce the study

Use 64-bit CPython 3.13. The exact installed packages are listed in `local_results/python_packages.txt`, and local hardware details are in `local_results/windows_host.json`. Benchmarks run in initialized processes. General FLINT initialization and applicable JIT/CUDA warmup precede each start signal. Formula setup, numerical work, synchronization, binary serialization and transfer to the controller take place during the window.

From the project root, with the benchmark environment active:

```bat
python -X utf8 performance/check_implementations.py
python -X utf8 performance/validate_streams.py
python -X utf8 performance/cutoff.py --output performance/repeat_cutoff
python -X utf8 performance/audit_results.py performance/repeat_cutoff
```

The shipped cutoff runner resumes an output directory only when its code fingerprint agrees. The independent audit checks every exact final output against an Arb enclosure and an MPFR cross-check. The report builder reads the audited published directory `cutoff_results/` and writes the CSVs, browser data, charts and LaTeX chapters. Compile `docs/Pi_Atlas_Report.tex` and `docs/Pi_Atlas_One_Second_Report.tex` with Tectonic.

## Publication strategies

Each entry first compares hard-cutoff pilots. The controller chooses the pilot with the longest verified final prefix, with complete report count breaking ties. No candidate value or partial sum passes between trials. Incremental implementations carry their block sums, exact coefficients or recurrence state forward within a trial. Other schedules repeatedly request larger native finite evaluations. The worker starts the next refinement immediately after each publication. The complete trial window has the same duration regardless of the age of its last message.

## Implementation choices

- Integer-polynomial series: native FLINT binary splitting, with exact recurrence polynomials generated once from the published expressions. No symbolic algebra is needed at runtime.
- Algebraic hypergeometric series: native finite rational-parameter sums and contiguous derivative sums; independent components can run concurrently. The extra denominator in the derivative sum is treated explicitly.
- Arctangent and rational digit-block formulas: component sums are independent native jobs, with native multiple-precision arithmetic and eligible internal parallel multiplication.
- Continued fractions: exact GMP integer matrix products in a binary tree, followed by a single division and the required root.
- AGM, Borwein and polygon methods: MPFR arithmetic, stable root expressions and precision selected for that formula. Dependent outer iterations remain serial.
- Nested constructions: stable MPFR half-angle chains and native finite inner and outer series. The full radical setup is included.
- Corrections: native finite summation followed by the specified rational correction. A slow series is not silently replaced with a different catalogue identity.
- Level-7 convolution: the published three-term recurrence for the same integer coefficients replaces the quadratic binomial loop.
- Other convolutions: exact GMP combinatorics and recurrences between adjacent inner terms.
- Slow sums, products and quadrature: compiled parallel compensated binary64 loops compete with native multiprecision implementations where applicable. CUDA kernels are eligible for ten independent sum/quadrature types when a compatible GPU is available and local validation passes.

## Sources and reproducibility

- FLINT finite hypergeometric kernels and summation conventions: https://flintlib.org/doc/arb_hypgeom.html
- Integer-polynomial binary splitting API: https://arblib.org/hypgeom.html
- FLINT threading: https://flintlib.org/doc/guide/conventions/threading.html
- Python-FLINT context and native arithmetic: https://python-flint.readthedocs.io/en/stable/general.html
- GMP / MPFR through gmpy2: https://gmpy2.readthedocs.io/en/stable/
- Level-7 coefficient recurrence and finite-sum identity, Hirschhorn, introduction: https://web.maths.unsw.edu.au/~mikeh/webpapers/paper182.pdf

`generate_plans.py` is an authoring tool requiring SymPy. Runtime uses the exact recurrence descriptions in `plans.json`. `streams.py` implements the publication schedules, `cutoff.py` controls fresh workers and the deadline, and `audit_results.py` independently checks the archived final outputs.
