# Downloads the energy kit once and puts it in your user folder, away from everything else. Delete that folder to remove it.
$ErrorActionPreference = 'Stop'; $ProgressPreference = 'SilentlyContinue'
$base = Join-Path $env:LOCALAPPDATA 'GodsPalette'; $kit = Join-Path $base 'energy-kit'; $tmp = Join-Path $base 'setup'; $py = Join-Path $kit 'python.exe'; $list = Join-Path $PSScriptRoot 'windows-kit.txt'; $mark = Join-Path $kit 'kit-ready.txt'
$want = (Get-FileHash $list -Algorithm SHA256).Hash
if ((Test-Path $mark) -and ((Get-Content $mark -TotalCount 1) -eq $want)) { Write-Host 'The energy kit is already installed.'; exit 0 }
$free = [math]::Round((Get-PSDrive ($base.Substring(0, 1))).Free / 1GB, 1); if ($free -lt 4) { Write-Host "Only $free GB is free. The setup needs about 4 GB while it works (about 1.3 GB after). Free up some space and try again."; exit 1 }
try {
    foreach ($d in $tmp, $kit) { if (Test-Path $d) { Remove-Item $d -Recurse -Force } }
    [void](New-Item -ItemType Directory -Force $tmp); [Net.ServicePointManager]::SecurityProtocol = 'Tls12'
    Write-Host 'Getting the installer...'; $zip = Join-Path $tmp 'mm.tar.bz2'
    Invoke-WebRequest -UseBasicParsing -Uri 'https://conda.anaconda.org/conda-forge/win-64/micromamba-2.10.0-1.tar.bz2' -OutFile $zip
    if ((Get-FileHash $zip -Algorithm SHA256).Hash -ne '5F16D17C6F363188752199F35792427E5CD3FB273490858213468969091064C9') { throw 'The installer did not match its checksum, so I stopped.' }
    & "$env:SystemRoot\System32\tar.exe" -xf $zip -C $tmp 'Library/bin/micromamba.exe'; if ($LASTEXITCODE) { throw 'Could not unpack the installer.' }
    Write-Host 'Getting the energy kit. This can take a few minutes...'
    & (Join-Path $tmp 'Library\bin\micromamba.exe') create --no-rc -y -r (Join-Path $tmp 'root') -p $kit --file $list; if ($LASTEXITCODE) { throw 'The energy kit did not install.' }
    if (-not (Test-Path $py)) { throw 'The energy kit is missing its main program.' }
    Set-Content $mark $want; Write-Host 'Installed.'
} catch { Write-Host ''; Write-Host "Setup stopped: $_"; if (Test-Path $kit) { Remove-Item $kit -Recurse -Force -ErrorAction SilentlyContinue }; exit 1 }
finally { if (Test-Path $tmp) { Remove-Item $tmp -Recurse -Force -ErrorAction SilentlyContinue } }
