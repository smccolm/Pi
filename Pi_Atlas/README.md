# Pi Atlas

A local research catalogue and runnable comparison lab for 229 pi constructions. Every entry includes a stable ID, a LaTeX statement, source links, a step definition, convergence notes, parallelism notes, and executable code.

## Start on Windows

1. Extract the whole ZIP into one folder.
2. Double-click `Start_Pi_Atlas.cmd`.
3. Your browser opens at `http://127.0.0.1:8765`.

Python 3.10 or later is required. Multiprecision arithmetic and math rendering dependencies are bundled, so no package installation or network connection is needed to run the lab. The launch window stays open; press Ctrl+C there to stop the service. If the default port is occupied, run `py -3 app.py serve --port 8766` from this folder.

On macOS or Linux, run `python3 app.py serve` from the extracted folder.

## What the application does

- Ten-second rankings show each formula's ten trials, correct digits per second, measured formula steps and, after audit, a convergence-based step estimate. The local results page reads each completed trial from disk. The report and its CSV exports are published after all entries pass the audit.

- Catalogue: run any of the 229 formulas, change its step count and working precision, and inspect the verified digits. Supported depth and lambda parameters are editable.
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
py -3 app.py run PI-HYP-025 --steps 8 --dps 200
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

## Research coverage and evidence

The catalogue is a finite, expandable inventory of 229 implemented approximation sequences. Related family members are labelled; parameter presets and computation backends do not receive extra IDs. Records are organized by mathematical family.

- All 17 explicit series in Ramanujan's 1914 paper are implemented.
- Every one of the 168 rows in Campbell, Cooper and Ye's Tables 5–11 has an audit outcome. There are 129 additional records, 24 exact duplicates, 11 divergent series and four undefined rows. A radical mistranscription in HTML was resolved against the original PDF.
- All 72 numbered Bailey items are classified in `results/search_coverage.json`. This ledger distinguishes implemented formulas, equivalents, unimplemented quadratures and quarantined source expressions.
- Madhava corrections, the nonic iteration, continued fractions, binomial sums and six proved examples from Sun's papers extend the range of mechanisms.
- The multilingual research routes and named remaining tasks are in `docs/RESEARCH_LOG.md`.

Every admitted entry can run in the application. The supplied numerical checks establish the accuracy of finite outputs. They do not constitute a proof of every infinite identity. Published theorem locators and explicit derivations provide the mathematical provenance. No historical novelty claim is made for the nested constructions.

The verifier constructs an exact integer enclosure using Machin's identity. An AGM calculation checks it through a distinct identity. Formula computations do not use the reference cache or a stored pi constant. Reference timing is reported separately and can benefit from caching.

Measurements retain their research dates: earlier runs on 4 December 2026, expansion runs on 5 December 2026. Shared-host timing and Python overhead affect rankings. Use the local benchmark for comparisons on your machine.

## Reproducing the research build

Runtime uses only Python and the bundled mpmath library. Optional authoring additionally uses SymPy, Matplotlib and lxml. The modular importer needs the source HTML saved as `research/ccy.html`; source articles are linked, not redistributed. The exact normalized mathematical data and audit are included.

```bat
py -3 build_catalogue.py
py -3 build_coverage.py
py -3 -m unittest discover -s tests -v
py -3 measure_revision.py
py -3 build_report.py
tectonic docs/Pi_Atlas_Report.tex
```

`import_modular_tables.py` and `integrate_modular.py` reproduce the table extraction, exact duplicate checks and numerical admission checks. `verify_modular_sources.py` supplies additional exact normalization checks. `extra_engine.py` contains the added correction, factorial, convolution and iteration implementations. `docs/revision_sections.tex` is part of the editable report source.

The full research queue remains open. Higher modular levels, more Sun identities, additional historical manuscripts, further quadratures and optimized arithmetic backends have explicit next tasks. They are not counted as implemented formulas.
