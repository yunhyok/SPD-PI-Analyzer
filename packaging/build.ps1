$ErrorActionPreference = "Stop"
Set-Location (Split-Path $PSScriptRoot -Parent)
$python = (Resolve-Path ".venv\Scripts\python.exe").Path
$version = & $python -c "from pi_analyzer import __version__; print(__version__)"
if ($LASTEXITCODE -or !$version) { throw "Missing version" }
$compiler = (Get-Command ISCC.exe -ErrorAction SilentlyContinue).Source
if (!$compiler) {
    $compiler = Get-Item "$env:ProgramFiles\Inno Setup *\ISCC.exe", "${env:ProgramFiles(x86)}\Inno Setup *\ISCC.exe" -ErrorAction SilentlyContinue |
        Sort-Object FullName -Descending | Select-Object -First 1 -ExpandProperty FullName
}
if (!$compiler) { throw "Install Inno Setup with Korean language files" }
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
$env:PYTHONUTF8 = "1"
& $python -m pytest -q
if ($LASTEXITCODE) { throw "Tests failed" }
& $python packaging/stage.py
if ($LASTEXITCODE) { throw "Staging failed" }

& $python -m PyInstaller --noconfirm --clean --onedir --windowed --noupx --name "SPD PI Analyzer" --icon build/app.ico `
    --hidden-import PySide6.QtSvg --copy-metadata pyamg --add-data "pi_analyzer/icon.svg:pi_analyzer" --add-data "pi_analyzer/solve.ptx:pi_analyzer" `
    --add-data "examples/demo.spd:examples" --exclude-module pytest --exclude-module IPython run_app.py
if ($LASTEXITCODE) { throw "PyInstaller failed" }
$log = Join-Path (Resolve-Path build).Path ("smoke-" + [guid]::NewGuid().ToString("N") + ".json")
$check = Start-Process -WindowStyle Hidden -Wait -PassThru -FilePath "dist\SPD PI Analyzer\SPD PI Analyzer.exe" `
    -ArgumentList @("--self-test", ('"' + $log + '"'))
if ($check.ExitCode -or !(Test-Path $log)) { throw "Frozen test failed. See $log" }
Get-Content $log -Encoding utf8
& $compiler /Qp "/DAppVersion=$version" packaging\installer.iss
if ($LASTEXITCODE) { throw "Inno Setup failed" }
$name = "SPD-PI-Analyzer-$version-Setup-x64.exe"
$digest = (Get-FileHash -Algorithm SHA256 -LiteralPath "dist\$name").Hash.ToLowerInvariant()
"$digest  $name" | Set-Content "dist\SPD-PI-Analyzer-$version-SHA256SUMS.txt" -Encoding ascii
Write-Output "$digest  $name"
