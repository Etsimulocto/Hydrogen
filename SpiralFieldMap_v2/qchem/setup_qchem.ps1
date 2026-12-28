# Creates the Python environment the quantum-chemistry solver uses.
# Location: %USERPROFILE%\.spiralfieldmap\qchem-venv (outside OneDrive, so it is
# not synced). Override with the SFM_QCHEM_PYTHON environment variable.
$ErrorActionPreference = "Stop"
$venv = Join-Path $env:USERPROFILE ".spiralfieldmap\qchem-venv"
if (-not (Test-Path "$venv\Scripts\python.exe")) { python -m venv $venv }
& "$venv\Scripts\python.exe" -m pip install -r (Join-Path $PSScriptRoot "requirements.txt")
& "$venv\Scripts\python.exe" -c "import pyscf, numpy, scipy; print('PySCF', pyscf.__version__, 'ready at', r'$venv')"
