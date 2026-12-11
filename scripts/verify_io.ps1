param(
    [string]$Gpp = "g++"
)

$ErrorActionPreference = "Stop"

# Refresh PATH from Machine + User environment if g++ is not yet in current session PATH
if (-not (Get-Command $Gpp -ErrorAction SilentlyContinue)) {
    $machinePath = [Environment]::GetEnvironmentVariable("Path", "Machine")
    $userPath = [Environment]::GetEnvironmentVariable("Path", "User")
    $env:PATH = "$userPath;$machinePath;$env:PATH"
}

Write-Host "=== [1/4] Compiler Version ==="
& $Gpp --version

Write-Host "`n=== [2/4] Strict Compilation Check (src/main.cpp) ==="
& $Gpp -O2 -std=c++17 -Wall -Wextra -Werror src/main.cpp -o tests/main_stub.exe
if ($LASTEXITCODE -ne 0) { throw "Compilation of src/main.cpp failed!" }
Write-Host "[OK] src/main.cpp compiled cleanly with zero warnings."

Write-Host "`n=== [3/4] Strict Compilation & Execution of Verification Suite (tests/verify_io.cpp) ==="
& $Gpp -O2 -std=c++17 -Wall -Wextra -Werror tests/verify_io.cpp -o tests/verify_io.exe
if ($LASTEXITCODE -ne 0) { throw "Compilation of tests/verify_io.cpp failed!" }
Write-Host "[OK] tests/verify_io.cpp compiled cleanly with zero warnings.`n"

& .\tests\verify_io.exe --keep-max
if ($LASTEXITCODE -ne 0) { throw "tests/verify_io.exe failed!" }

Write-Host "`n=== [4/4] End-to-End Standalone main_stub.exe Check on Sample 1 & Max-Scale Input ==="
cmd /c ".\tests\main_stub.exe < tests\sample1.in > tests\tmp_sample1.out"
$sampleOut = (Get-Content -Raw tests\tmp_sample1.out).TrimEnd("`r", "`n")
if ($sampleOut -ne "1 2 3 4") {
    throw "Unexpected output on sample1.in: '$sampleOut'"
}
Write-Host "[PASS] Standalone main_stub.exe on sample1.in -> '$sampleOut'"

$sw = [System.Diagnostics.Stopwatch]::StartNew()
$proc = Start-Process -FilePath ".\tests\main_stub.exe" -RedirectStandardInput "tests\tmp_max_500_5000.in" -RedirectStandardOutput "tests\tmp_max.out" -NoNewWindow -PassThru -Wait
$sw.Stop()
if ($proc.ExitCode -ne 0) { throw "main_stub.exe exited with $($proc.ExitCode)" }
$maxTokens = ((Get-Content -Raw tests\tmp_max.out).Trim() -split '\s+').Count
if ($maxTokens -ne 500) {
    throw "Expected 500 tokens from main_stub.exe, got $maxTokens"
}
Write-Host ("[PASS] Standalone main_stub.exe end-to-end on N=500, M=5000 -> 500 tokens in {0:N2} ms (including process spawn)" -f $sw.Elapsed.TotalMilliseconds)

Remove-Item -Force tests\tmp_*, tests\main_stub.exe, tests\verify_io.exe -ErrorAction SilentlyContinue
Write-Host "`n=== CLEANUP COMPLETE ==="
