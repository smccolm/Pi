# Chudnovsky on the Ryzen 9 7950X

The native Windows x64 kernel computes a finite Chudnovsky sum and retains three integers and a power-of-two shift representing the completed prefix. It uses the FLINT 3.6 DLL in the project's Python environment. The controller gives each worker ten seconds and accepts the last complete number it receives before the deadline. It stores that number as an exact binary value and verifies the decimal prefix after the timing runs.

## Reproduce the C comparison

From the workspace root in PowerShell, run the following commands. The paired run alternates which implementation runs first and gives each implementation ten trials.

~~~powershell
Set-Location E:\Pi\Pi_Atlas\performance\chudnovsky
$python = 'E:\Pi\.venv\Scripts\python.exe'
& $python build.py
& $python check_finite.py
& $python -u experiment.py run --paired --repeats 10 --workers 32 --cancel 0 --schedule 2 4900000 --stride 300000 --out repeat-native
~~~

## Reproduce the y-cruncher comparison

The separate run uses y-cruncher 0.8.7.9547b with its Windows Zen 4 executable. Set the executable path to the extracted release if it is in a different directory. The harness reads the full hexadecimal output, converts it to an exact binary value and sends it through the same timed pipe as the C implementation. The solver's log records its formula and actual term count. [Official releases](https://github.com/Mysticial/y-cruncher/releases)

~~~powershell
$solver = 'E:\Pi\.work\y-cruncher v0.8.7.9547b\Binaries\22-ZN4 ~ Kizuna.exe'
& $python -u external.py --exe $solver --hex 1000 240000000 --stride 120000000 --repeats 10 --out repeat-y
~~~

Choose a new output directory for a fresh experiment. Reusing a directory with matching settings resumes the saved trials. Each result directory contains the trial records, binary certificates, configuration and a summary of verified scores.
