@echo off
setlocal
set PYTHONUTF8=1
cd /d "%~dp0"
if not exist .performance-venv\Scripts\python.exe (
  py -3 -m venv .performance-venv
  if errorlevel 1 goto fail
)
.performance-venv\Scripts\python.exe -m pip install -r performance\requirements.txt matplotlib
if errorlevel 1 goto fail
where nvidia-smi >nul 2>nul
if not errorlevel 1 (
  echo NVIDIA driver detected. Installing optional CUDA 12 runtime packages.
  .performance-venv\Scripts\python.exe -m pip install "cupy-cuda12x[ctk]==14.2.0"
  if errorlevel 1 echo CUDA installation failed. CPU benchmarks will still run.
)
.performance-venv\Scripts\python.exe performance\check_implementations.py
if errorlevel 1 goto fail
.performance-venv\Scripts\python.exe -u performance\benchmark.py --repeats 3 --output performance\local_results
if errorlevel 1 goto fail
.performance-venv\Scripts\python.exe -u performance\validate_streams.py
if errorlevel 1 goto fail
.performance-venv\Scripts\python.exe -u performance\cutoff.py
if errorlevel 1 goto fail
.performance-venv\Scripts\python.exe -u performance\audit_results.py
if errorlevel 1 goto fail
.performance-venv\Scripts\python.exe -u performance\build_report.py
if errorlevel 1 goto fail
where tectonic >nul 2>nul
if not errorlevel 1 (
  tectonic docs\Pi_Atlas_Report.tex
  if errorlevel 1 goto fail
  tectonic docs\Pi_Atlas_One_Second_Report.tex
  if errorlevel 1 goto fail
)
echo.
echo Results: performance\cutoff_results\One_Second_Results.csv
echo Full measured data: performance\cutoff_results\all_results.json
echo Re-running resumes completed formulas. Use a new cutoff output folder for a fresh measurement.
pause
exit /b 0
:fail
echo The benchmark could not complete. The error above identifies the failed step.
pause
exit /b 1
