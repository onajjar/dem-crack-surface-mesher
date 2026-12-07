[CmdletBinding()]
param(
    [string]$PythonExecutable = "",
    [switch]$CheckOnly
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

$projectRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..")).Path
$requirementsPath = Join-Path $projectRoot "requirements.txt"
$constraintsPath = Join-Path $projectRoot "constraints-baseline.txt"
$venvPath = Join-Path $projectRoot ".venv"
$venvPython = Join-Path $venvPath "Scripts\python.exe"
$minimumVersion = [Version]"3.10"
# The pinned packages (constraints-baseline.txt) have ready-made builds up to
# this version, which CI tests; newer ones would compile SciPy from source.
$maximumVersion = [Version]"3.13"
function Test-SupportedVersion([Version]$Version) {
    $minor = [Version]"$($Version.Major).$($Version.Minor)"
    return ($minor -ge $minimumVersion) -and ($minor -le $maximumVersion)
}
$smartAppControlHint = @"
Smart App Control can block unsigned native modules, including the h5py
modules that pip installs; DEAP fitting and HDF5 results then fail in .venv.
If that happens, use the signed Conda packages instead:
  conda env create -f environment-windows.yml
  conda activate dem-crack-mesher
See "Smart App Control" in README.md.
"@

function Get-SmartAppControlState {
    # 0 = off, 1 = on (enforced), 2 = evaluation; $null when not available.
    try {
        $policy = Get-ItemProperty -LiteralPath "HKLM:\SYSTEM\CurrentControlSet\Control\CI\Policy" `
            -Name "VerifiedAndReputablePolicyState" -ErrorAction Stop
        return [int]$policy.VerifiedAndReputablePolicyState
    } catch {
        return $null
    }
}

function Resolve-ApplicationPaths {
    param(
        [Parameter(Mandatory = $true)]
        [string]$Name
    )

    @(
        Get-Command $Name -CommandType Application -All -ErrorAction SilentlyContinue |
            ForEach-Object { [string]$_.Source } |
            Where-Object { -not [string]::IsNullOrWhiteSpace($_) } |
            Select-Object -Unique
    )
}

foreach ($requiredPath in @($requirementsPath, $constraintsPath)) {
    if (-not (Test-Path -LiteralPath $requiredPath -PathType Leaf)) {
        throw "Required setup file is missing: $requiredPath"
    }
}

$candidateSpecs = @()
if ($PythonExecutable) {
    $resolvedExplicitPaths = @(Resolve-ApplicationPaths -Name $PythonExecutable)
    if ($resolvedExplicitPaths.Count -eq 0) {
        throw "Python executable not found: $PythonExecutable"
    }
    foreach ($resolvedPath in $resolvedExplicitPaths) {
        $candidateSpecs += [PSCustomObject]@{
            Label = "$PythonExecutable [$resolvedPath]"
            Command = [string]$resolvedPath
            Arguments = @()
        }
    }
} elseif ($env:PYTHON_BIN) {
    $resolvedEnvironmentPaths = @(Resolve-ApplicationPaths -Name $env:PYTHON_BIN)
    if ($resolvedEnvironmentPaths.Count -eq 0) {
        throw "PYTHON_BIN does not identify an executable: $($env:PYTHON_BIN)"
    }
    foreach ($resolvedPath in $resolvedEnvironmentPaths) {
        $candidateSpecs += [PSCustomObject]@{
            Label = "PYTHON_BIN [$resolvedPath]"
            Command = [string]$resolvedPath
            Arguments = @()
        }
    }
} else {
    foreach ($candidate in @(
        [PSCustomObject]@{ Name = "python"; Arguments = @() },
        [PSCustomObject]@{ Name = "py"; Arguments = @("-3.13") },
        [PSCustomObject]@{ Name = "py"; Arguments = @("-3.12") },
        [PSCustomObject]@{ Name = "py"; Arguments = @("-3.11") },
        [PSCustomObject]@{ Name = "py"; Arguments = @("-3.10") },
        [PSCustomObject]@{ Name = "py"; Arguments = @("-3") },
        [PSCustomObject]@{ Name = "python3"; Arguments = @() }
    )) {
        foreach ($resolvedPath in @(Resolve-ApplicationPaths -Name $candidate.Name)) {
            $candidateSpecs += [PSCustomObject]@{
                Label = "$($candidate.Name) $($candidate.Arguments -join ' ') [$resolvedPath]".Replace("  ", " ")
                Command = [string]$resolvedPath
                Arguments = $candidate.Arguments
            }
        }
    }
}

$selectedPython = $null
$rejections = @()
foreach ($candidate in $candidateSpecs) {
    try {
        $prefixArguments = @($candidate.Arguments)
        $versionText = & $candidate.Command @prefixArguments -c `
            "import sys; print('.'.join(map(str, sys.version_info[:3])))" 2>$null
        if ($LASTEXITCODE -ne 0) {
            $rejections += "$($candidate.Label): could not run Python"
            continue
        }
        $version = [Version](($versionText | Select-Object -Last 1).Trim())
        if (-not (Test-SupportedVersion $version)) {
            $rejections += "$($candidate.Label): Python $version is not $minimumVersion to $maximumVersion"
            continue
        }
        $selectedPython = [PSCustomObject]@{
            Label = $candidate.Label
            Command = $candidate.Command
            Arguments = $prefixArguments
            Version = $version
        }
        break
    } catch {
        $rejections += "$($candidate.Label): $($_.Exception.Message)"
    }
}

if ($null -eq $selectedPython) {
    $details = if ($rejections.Count) { "`n" + ($rejections -join "`n") } else { "" }
    throw @"
Python $minimumVersion to $maximumVersion was not found.$details
The pinned packages have ready-made builds for these versions only.
Install Python 3.13 (python.org, or: winget install Python.Python.3.13) and
run this script again, or create the Conda environment,
which needs no further setup:
  conda env create -f environment-windows.yml
  conda activate dem-crack-mesher
Or use the container workflow without host Python:
  docker compose build
  docker compose run --rm mesher --headless examples/docker/constant-planes.ini --validate-only
"@
}

Write-Host "Project root: $projectRoot"
Write-Host "Selected Python: $($selectedPython.Command) ($($selectedPython.Version))"

$smartAppControlOn = (Get-SmartAppControlState) -eq 1
if ($smartAppControlOn) {
    Write-Warning "Smart App Control is on.`n$smartAppControlHint"
}

if ($CheckOnly) {
    Write-Host "Setup check passed. No environment was created."
    return
}

if (-not (Test-Path -LiteralPath $venvPython -PathType Leaf)) {
    Write-Host "Creating virtual environment: $venvPath"
    & $selectedPython.Command @($selectedPython.Arguments) -m venv $venvPath
    if ($LASTEXITCODE -ne 0) {
        throw "Python failed to create the virtual environment."
    }
} else {
    Write-Host "Reusing virtual environment: $venvPath"
}

$venvVersionText = & $venvPython -c `
    "import sys; print('.'.join(map(str, sys.version_info[:3])))"
if ($LASTEXITCODE -ne 0) {
    throw "The virtual-environment Python executable could not run: $venvPython"
}
$venvVersion = [Version](($venvVersionText | Select-Object -Last 1).Trim())
if (-not (Test-SupportedVersion $venvVersion)) {
    # Typically left by an earlier attempt with an unsupported Python.
    Write-Host "The existing .venv uses Python $venvVersion; recreating it with $($selectedPython.Version)."
    & $selectedPython.Command @($selectedPython.Arguments) -m venv --clear $venvPath
    if ($LASTEXITCODE -ne 0) {
        throw "Python failed to recreate the virtual environment."
    }
}

& $venvPython -m pip install --no-user --upgrade pip
if ($LASTEXITCODE -ne 0) {
    throw "pip upgrade failed."
}
& $venvPython -m pip install --no-user -r $requirementsPath -c $constraintsPath
if ($LASTEXITCODE -ne 0) {
    throw "Runtime dependency installation failed."
}

# Installing is not enough: Windows code integrity can refuse to load the
# installed native modules, which only shows up at import time.
& $venvPython -c "import h5py, matplotlib, meshio, numpy, pywt, scipy; print('Import check passed.')"
if ($LASTEXITCODE -ne 0) {
    $reason = if ($smartAppControlOn) { "`n$smartAppControlHint" } else { "" }
    throw "The dependencies installed, but Python could not import them.$reason"
}

Write-Host "Windows environment is ready."
Write-Host "Activate it with: .\.venv\Scripts\Activate.ps1"
Write-Host "Launch the Workbench with: python dem_crack_mesher.py"
