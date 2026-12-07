# Pi Atlas

Pi Atlas benchmarks how many consecutive decimal places of π a formula can deliver before a hard wall-clock cutoff. The report opens with four optimized formulas on an AMD Ryzen 9 7950X and follows with a 229-entry, ten-second catalogue. Each ranked entry includes its equation, copyable LaTeX, throughput, step counts, and algorithm. [Read the report (PDF)](Pi_Atlas_Report.pdf) · [LaTeX source and figures](Pi_Atlas/docs/Pi_Atlas_LaTeX_Source.zip)

## Refined 20-second benchmark

Each formula ran ten times. All ten runs for each formula produced the same verified decimal prefix. The score uses the last complete result received by the deadline and counts digits after the decimal point.

| Rank | Formula | Correct digits in 20 s | Mean correct digits/s |
|---:|---|---:|---:|
| 1 | PI-HYP-018 · Chudnovsky | 823,618,067 | 41,180,903.35 |
| 2 | PI-HYP-017 · Ramanujan 1103 | 605,672,351 | 30,283,617.55 |
| 3 | PI-HYP-012 · Ramanujan equation 39 | 499,709,792 | 24,985,489.60 |
| 4 | Campbell-13260 | 316,978,838 | 15,848,941.90 |

Campbell represented 2,060,000 original terms through nine quartic elliptic updates. The matched-precision profile in the report shows where those updates spend their time. [Verified ranking and timings](Pi_Atlas/performance/campbell_landen_profile/results/comparison.json) · [Stage profiles](Pi_Atlas/performance/campbell_landen_profile/results/profile-comparison.json) · [Implementation](Pi_Atlas/performance/campbell_landen_profile/kernels.py)

## Explore the project

- Open the local catalogue by running `Pi_Atlas/Start_Pi_Atlas.cmd` on Windows. [Application and command-line guide](Pi_Atlas/README.md)
- Browse formulas, implementations, and score records. [Formula inventory](Pi_Atlas_Inventory.csv) · [Benchmark source and results](Pi_Atlas/performance)
- The Zen 4 experiments used y-cruncher v0.8.7 build 9547. The saved configurations record the engine digest, scheduling settings, and per-trial evidence. [Experiment settings](Pi_Atlas/performance/campbell_landen_profile/settings.json)

## Full verification data

The release contains ZIP archives of the numerical certificates, hexadecimal output, and detailed results from the earlier benchmarks. Each ZIP extracts independently. To restore the complete dataset, download all the numbered archives and extract each at the repository root, alongside `Pi_Atlas_Report.pdf`. Their internal paths place each file back in the directory where the benchmark recorded it. [Download benchmark evidence](https://github.com/smccolm/Pi/releases/tag/atlas-2026-12-06) · [Archive and individual-file SHA-256 checksums](evidence-manifest.json)
