# Pi Atlas

A local research catalogue and runnable comparison lab for 58 pi constructions. Every entry includes a stable ID, a LaTeX statement, source links, a step definition, convergence notes, parallelism notes, and executable code.

## Start on Windows

1. Extract the whole ZIP into one folder.
2. Double-click `Start_Pi_Atlas.cmd`.
3. Your browser opens at `http://127.0.0.1:8765`.

Python 3.10 or later is required. Multiprecision arithmetic and math rendering dependencies are bundled, so no package installation or network connection is needed to run the lab. The launch window stays open; press Ctrl+C there to stop the service. If the default port is occupied, run `py -3 app.py serve --port 8766` from this folder.

On macOS or Linux, run `python3 app.py serve` from the extracted folder.

## What the application does

- Catalogue: run any of the 58 formulas, change its step count and working precision, and inspect the verified digits. Supported depth and lambda parameters are editable.
- Precision by step: compare chosen formulas with linear or logarithmic axes. Switch between matching decimal digits and absolute-error precision. Automatic working precision is capped at 20,000 digits.
- Time to precision: select a digit target, formula set and per-formula budget. Results contain median compute time, verification time and total search time. An unmet target is reported explicitly.
- Digit extraction: use BBP to generate a remote hexadecimal block and check it independently.
- Export current tables to CSV or JSON. Load the included measured examples without redoing their computations.

## Definitions and fair comparisons

```math
d_N=\max\{0,\lfloor-\log_{10}|p_N-\pi|\rfloor\},\qquad
c_N=\max\{d\in\mathbb{Z}_{\geq0}:\lfloor10^{d}p_N\rfloor=\lfloor10^{d}\pi\rfloor\}.
```

The second metric counts matching fractional digits and requires the integer part to match. Counts are capped at 15 digits below working precision. Equality at finite precision is never reported as infinitely many correct digits. The displayed error bound is rounded for readability; the internal reference enclosure and prefix comparisons use exact integers and rational arithmetic.

Iterative methods can stop early once working precision makes further updates unrepresentable. One step means what the selected record says. A Machin round includes one term from each angle; an iteration can contain several roots and multiplications; a nested step can include more than 1,600 radical updates. This is a comparison of defined approximants, not equal amounts of work.

Compute timings start before coefficient and radical setup. Independent verification is timed separately. Target selection doubles the step count until sufficient; the selected count is not claimed to be the minimum. Repeats are fresh computations at the same working precision. The benchmark does not optimize a precision schedule for each algorithm.

Binary and parallel backends are supplied for Chudnovsky. Parallel workers use separate spawned Python processes, including startup, transfer and merge time. Other entries use direct recurrences. Potential parallelism is documented separately from implemented parallelism. There is no GPU backend and no record-scale arithmetic engine.

## Command-line examples

```bat
py -3 app.py run PI-IMG-005 --steps 8 --dps 200
py -3 app.py run PI-CMP-002 --steps 2 --dps 2100
py -3 app.py run PI-ARC-010 --steps 3 --dps 400 --depth 166
py -3 app.py run PI-HYP-018 --steps 80 --dps 1100 --backend parallel --workers 2
py -3 app.py benchmark --digits 100 --budget 3 --ids PI-HYP-018 PI-HYP-019 PI-ITR-002
py -3 app.py hex --position 1000 --count 16
py -3 -m unittest discover -s tests -v
```

## Files

- `catalogue.json`: canonical records, LaTeX and source bibliography.
- `engine.py`: all formula implementations, rational reference enclosure, metrics and timing.
- `app.py`: local server and command-line interface.
- `static/`: offline browser application and KaTeX 0.16.22.
- `vendor/mpmath/`: mpmath 1.3.0, with its license in `vendor/MPMATH_LICENSE`.
- `tests/test_engine.py`: mathematical and numerical validation.
- `results/`: measured profiles, target benchmarks, hardware context and validation log.
- `docs/Pi_Atlas_Report.pdf` and `.tex`: summary, methodology, derivations and full catalogue.
- `docs/RESEARCH_LOG.md`: progressive research notes.
- `build_catalogue.py`, `build_report.py`, `measure.py`: reproducible authoring and measurement scripts. Catalogue authoring additionally needs SymPy; chart generation needs Matplotlib; PDF building needs a LaTeX installation. These are not required to run the app.

## Evidence limits

The inventory is curated and finite, not exhaustive. It contains related family members and equivalent formulations, which are labelled. Parameter presets are not counted again. The five supplied image formulas passed 500-digit numerical checks and match Table 7 of Campbell, Cooper and Ye (2026), level 2, with N = 7, 15, 23, 35 and 71. `verify_image_sources.py` reproduces exact algebraic comparisons of the denominators, coefficient ratios and normalization factors using SymPy. This establishes correspondence to published identities; it does not determine their first historical appearance. The conversation constructions have elementary derivations in the report, but no established historical novelty claim.

The verifier builds an integer enclosure using Machin’s identity. An AGM computation checks that reference through a different mathematical route. For the Machin catalogue entry, the verifier uses an independent exact implementation of the same identity; the AGM cross-check is the distinct-identity check. Verification establishes the accuracy of computed finite results, not a proof of every infinite identity.

The reference cache is reused during a session and its timing can therefore be small on later checks. Formula computations do not use that cache. Browser and process startup outside the actual computation are excluded except for explicitly spawned parallel workers. Shared-host noise and Python overhead affect measured timings. Rerun on your own machine before making hardware decisions.

## Conversation reconstruction

The earlier assistant’s final displayed expression was not present in the supplied conversation text. The two nested entries reconstruct the visible half-angle and nested-series description, with explicit coefficients and truncation conventions. Their formulas and error bounds are stated in the report; no claim of exact transcription of the unavailable display is made.
