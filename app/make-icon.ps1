# Puts a God's Palette icon on the desktop and in the Start menu.
$app = $PSScriptRoot; $sh = New-Object -ComObject WScript.Shell
foreach ($d in [Environment]::GetFolderPath('Desktop'), [Environment]::GetFolderPath('Programs')) {
    $s = $sh.CreateShortcut((Join-Path $d "Gods Palette.lnk"))
    $s.TargetPath = "$env:SystemRoot\System32\WindowsPowerShell\v1.0\powershell.exe"
    $s.Arguments = '-NoProfile -ExecutionPolicy Bypass -WindowStyle Hidden -File "' + (Join-Path $app 'open.ps1') + '"'
    $s.WorkingDirectory = $app; $s.IconLocation = (Join-Path $app 'icon.ico') + ',0'; $s.WindowStyle = 7; $s.Description = "God's Palette"; $s.Save()
}
Write-Host ""; Write-Host "Done. There's a Gods Palette icon on your desktop."
Write-Host "To keep it on the taskbar: right-click it, pick 'Show more options' if you see it, then 'Pin to taskbar'."
