# Ten-second Pi Atlas dataset

Each scored trial runs one catalogue implementation in a fresh initialized Windows process. The controller uses a 10,000,000,000 ns wall-clock window. It timestamps an approximation after receiving its entire message and requests worker termination at the deadline. Only the last complete on-time value determines the score. Ten scored trials per formula follow configuration testing. Each formula runs separately.

## Reading the records

- `Ten_Second_Rankings.csv` gives one row per formula. The best verified decimal prefix determines rank. Ties share a rank. Throughput is the score divided by ten seconds.
- `Ten_Second_Trials.csv` records all ten scores, measured and estimated formula steps, checkpoint times, CPU use, and exact-value certificate hashes.
- `windows/<formula>/trial-NN.json` is written immediately after each scored window. It includes every accepted checkpoint timestamp, step count and payload size, along with the worker exit code and final verification evidence. The two `pilot-NN.json` files record the configurations tested before scoring.
- `certificates/<sha256>.bin` contains the accepted value. Bytes 0 through 7 encode a signed 64-bit little-endian exponent. The remaining bytes encode a signed little-endian two’s-complement integer mantissa. The exact approximation is the mantissa multiplied by two raised to the exponent. Identical values share a file.
- `environment.json` identifies the PC, numeric libraries, timing window, and source-file digests. `preflight.json` includes direct finite checks, exact arctangent identity checks, and matched-work kernel timings.
- `step_models.json` gives the convergence parameters used to estimate a step count from an achieved prefix. The measured count in a trial is the truncation index or number of completed updates in its accepted publication. Compound formulas report the inner work separately.
- `audit.json` records the independent decimal-text check, serial timing check and certificate count. `published.json` contains the final CSV and PDF hashes.

The per-window files appear during collection. Aggregate exports and the final reports are published after the numerical audit.

## Reproduction

The Windows runner uses the dependencies in `performance/requirements.txt`, the catalogue and the arithmetic kernels in `performance`. From the atlas directory, `python performance/ten_preflight.py` checks the finite implementations and `python performance/ten_study.py` runs or resumes collection. A file lock prevents simultaneous studies in the same results directory. Use a separate project copy for an independent repeat. The resume check verifies the host and source hashes before accepting existing records.

After all entries finish, `performance/ten_publish.py` audits the evidence, exports the tables, and typesets the reports with Tectonic. Its `--pdf-python` argument names a Python installation with PyMuPDF and Pillow for the PDF checks.

