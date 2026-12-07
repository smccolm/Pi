# Campbell's 153-digit-per-term series

This standalone Windows experiment evaluates the \(r=13260\) series in John M. Campbell's *An extension of the Chudnovsky algorithm*. The algebraic coefficients come from equations (7)–(18). [Paper and reference implementation](https://arxiv.org/html/2403.07291v1)

For a checkpoint of \(N\) terms the worker forms the finite approximation

\[
\pi_N=\left[\sum_{k=0}^{N-1}
  \frac{(1/6)_k(1/2)_k(5/6)_k}{(k!)^3}(a+bk)z^k\right]^{-1}.
\]

The C kernel writes the summand using \(w=z/1728\) and the integer coefficient \(C_k=(6k)!/[(3k)!(k!)^3]\). Short blocks share tables of \(w^j\) and \((a/b+j)w^j\). Integer dot products form each block. FLINT evaluates independent ranges on the CPU, using fewer working bits for the small late terms. The solver adds each completed range to the accumulated sum. All coefficient evaluation, power-table construction, summation and publication occur inside the timed window.

## Reproduce the experiment

From PowerShell on the benchmark PC, use a fresh output folder for a new set of ten trials.

~~~powershell
Set-Location E:\Pi\Pi_Atlas\performance\campbell
$python = 'E:\Pi\.venv\Scripts\python.exe'
& $python build.py
& $python check_formula.py
& $python -u run_campbell.py --out repeat --workers 32 --width 32 --groups 32 --ends 16000 22000 24000
~~~

The worker first sends a two-term value, publishes the scheduled partial sums, and attempts a larger target if time remains. The controller terminates each worker after ten seconds. Its score is the number of consecutive correct decimal places after the decimal point in the last complete binary value received by the deadline. The verifier checks the decimal reference against Arb and MPFR after timing.

The scored outputs are in [results](results/summary.json). Each trial file contains its checkpoint timestamps, term counts, certificate hash and first mismatching digit. The source and binary hashes are in [configuration.json](results/configuration.json). The tuning files and pilot directories contain separate calibration measurements.
