param(
    [string]$Python = "python"
)

$ErrorActionPreference = "Stop"
Set-Location -LiteralPath $PSScriptRoot

function Invoke-PythonStep {
    param(
        [Parameter(Mandatory = $true)]
        [string[]]$Arguments
    )

    & $Python @Arguments
    if ($LASTEXITCODE -ne 0) {
        throw "Python step failed with exit code ${LASTEXITCODE}: $($Arguments -join ' ')"
    }
}

Invoke-PythonStep -Arguments @("generate_benchmark_data.py")
Invoke-PythonStep -Arguments @(
    "run_bex_with_peak_memory.py",
    "benchmark_lasso_bex.m",
    "lasso_ready.marker",
    "lasso_bex_memory.json"
)
Invoke-PythonStep -Arguments @("benchmark_lasso_python.py")
Invoke-PythonStep -Arguments @(
    "run_bex_with_peak_memory.py",
    "benchmark_dbscan_bex.m",
    "dbscan_ready.marker",
    "dbscan_bex_memory.json"
)
Invoke-PythonStep -Arguments @("benchmark_dbscan_python.py")
Invoke-PythonStep -Arguments @("summarize_revision_benchmarks.py")

Write-Host "Revision benchmarks completed."
