$workspace = Split-Path -Parent $PSScriptRoot
$install = 'D:\openTELEMAC\9.1.1'
& {
    . "$install\openTELEMAC.ps1"
}
$env:PYTHONPATH = "$workspace\src;$workspace\pputils;$install\scripts\python3"
$env:PYTHONDONTWRITEBYTECODE = '1'
$env:PYTHONOPTIMIZE = '0'
$env:PYTHONNOUSERSITE = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:TEMP = $env:TMP = $env:TMPDIR = "$PSScriptRoot\tmp"
[void][IO.Directory]::CreateDirectory($env:TEMP)
