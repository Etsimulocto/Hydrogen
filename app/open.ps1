# Opens God's Palette: starts Julia out of sight if it isn't running yet, then opens the window.
$app = $PSScriptRoot; $url = 'http://127.0.0.1:8770/'; $log = Join-Path $app 'log.txt'
function Say($t) { Write-Host $t; try { [void](New-Object -ComObject WScript.Shell).Popup($t, 0, "God's Palette", 48) } catch { } }
function Up { try { "$((Invoke-WebRequest -UseBasicParsing -TimeoutSec 2 -Uri ($url + 'hello')).Content)" -eq 'gods-palette' } catch { $false } }
if (-not (Up)) {
    $julia = (Get-Command julia -ErrorAction SilentlyContinue | Select-Object -First 1).Source
    if (-not $julia) { $julia = @("$env:USERPROFILE\.juliaup\bin\julia.exe", "$env:LOCALAPPDATA\Microsoft\WindowsApps\julia.exe") + @(Get-ChildItem "$env:LOCALAPPDATA\Programs\Julia*\bin\julia.exe" -ErrorAction SilentlyContinue | ForEach-Object FullName) | Where-Object { Test-Path $_ } | Select-Object -Last 1 }
    if (-not $julia) { Say "I couldn't find Julia on this computer. Open a terminal, type julia, and see if it starts."; exit 1 }
    $o = @{ FilePath = $julia; ArgumentList = @('--startup-file=no', ('"' + (Join-Path $app 'server.jl') + '"'), '--log'); WorkingDirectory = $app; PassThru = $true }
    if ($env:OS -eq 'Windows_NT') { $o.WindowStyle = 'Hidden' }
    Remove-Item $log -ErrorAction SilentlyContinue; $p = Start-Process @o; $end = (Get-Date).AddSeconds(90); $ok = $false
    while ((Get-Date) -lt $end) {
        if (Up) { $ok = $true; break }
        if ($p.HasExited) { Start-Sleep -Milliseconds 300; $ok = Up; break }
        Start-Sleep -Milliseconds 200
    }
    if (-not $ok) { Say ("Julia didn't get going. Double-click palette-check.bat to see more. What it said:`n`n" + ((Get-Content $log -ErrorAction SilentlyContinue | Select-Object -Last 12) -join "`n")); exit 1 }
}
$web = foreach ($n in 'msedge.exe', 'chrome.exe') { foreach ($r in 'HKCU:', 'HKLM:') { try { (Get-ItemProperty "$r\SOFTWARE\Microsoft\Windows\CurrentVersion\App Paths\$n" -ErrorAction Stop).'(default)' } catch { } } }
$web = $web | Where-Object { $_ -and (Test-Path $_) } | Select-Object -First 1
if ($web) { Start-Process -FilePath $web -ArgumentList "--app=$url", '--window-size=1400,900' } else { Start-Process $url }
