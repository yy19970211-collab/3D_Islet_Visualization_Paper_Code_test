<#
.SYNOPSIS
  Regenerate automatic wave-origin (WI) outputs from raw_data with Mathematica 13.2.1.

.DESCRIPTION
  Reads raw_to_WI/islet_manifest.csv and launches the cohort scripts in
  raw_to_WI/scripts/. A full run processes all 58 final islets and writes
  <package>/rerun_WIs/<cohort>/<islet>/. Smoke mode processes GCG Islet_1_1,
  CYN Islet_4_2 and ablation Islet_1_1, writing to <package>/rerun_WIs_smoke/
  unless -OutRoot is given explicitly.

  Per-islet stdout/stderr logs and a run_summary.csv are written to
  <OutRoot>/_logs/. After a run, verify outputs with:
    python raw_to_WI/compare_WIs.py --generated-dir rerun_WIs
  (or --smoke for the smoke output directory).

.PARAMETER Cohort
  all (default), GCG, CYN, or ablation.

.PARAMETER Islet
  One or more islet IDs, e.g. -Islet Islet_1_1 or -Islet Islet_1_1,Islet_4_2.
  Combine with -Cohort when the same Islet ID exists in several cohorts.

.PARAMETER Smoke
  Run the three smoke islets: GCG Islet_1_1, CYN Islet_4_2, ablation Islet_1_1.

.PARAMETER OutRoot
  Output root, relative to the package root or absolute. Default rerun_WIs;
  with -Smoke the default is rerun_WIs_smoke.

.PARAMETER MaxParallel
  Maximum concurrent Mathematica kernels. Default 4.

.PARAMETER TimeoutMinutes
  Per-islet timeout in minutes (0 = no timeout). Default 45.

.PARAMETER SkipExisting
  Skip an islet when all expected outputs already exist and are non-empty.

.PARAMETER DryRun
  Validate the manifest and selected raw inputs, print the resolved tasks, and
  exit without launching Mathematica.

.PARAMETER WolframScript
  Path to wolframscript.exe. Default order: this parameter, WOLFRAMSCRIPT env
  var, Mathematica 13.2.1 under Program Files, then wolframscript on PATH.

.PARAMETER SkipVersionCheck
  Do not enforce a Mathematica 13.2.1 kernel.

.NOTES
  The version gate compares the full three-part Mathematica version string
  (e.g. "13.2.1 for Microsoft Windows ...") with 13.2.1, so a 13.2.0 kernel
  is rejected.  Verification scope of this release: the bundled 3-islet smoke
  outputs were produced with this pipeline and their 6/6 main-WI files match
  the canonical WIs byte-for-byte.  Expected SHA-256 values for the full
  58-islet run are in expected_WI_sha256.csv; the full-run output and log are
  not bundled.  The bundled smoke outputs provide a compact regression check
  of this same pipeline.
#>
[CmdletBinding()]
param(
  [ValidateSet('all', 'GCG', 'CYN', 'ablation')]
  [string]$Cohort = 'all',
  [string[]]$Islet = @(),
  [switch]$Smoke,
  [string]$OutRoot = 'rerun_WIs',
  [int]$MaxParallel = 4,
  [int]$TimeoutMinutes = 45,
  [switch]$SkipExisting,
  [switch]$DryRun,
  [string]$WolframScript = '',
  [switch]$SkipVersionCheck
)

$ErrorActionPreference = 'Stop'

$RawToWI = $PSScriptRoot
$PkgRoot = Split-Path -Parent $RawToWI
$ManifestPath = Join-Path $RawToWI 'islet_manifest.csv'
$ScriptsDir = Join-Path $RawToWI 'scripts'

if ($MaxParallel -lt 1) { throw "-MaxParallel must be at least 1." }
if ($TimeoutMinutes -lt 0) { throw "-TimeoutMinutes must be 0 or greater." }
if (-not (Test-Path -LiteralPath $ManifestPath -PathType Leaf)) {
  throw "Manifest not found: $ManifestPath"
}
if (-not (Test-Path -LiteralPath $ScriptsDir -PathType Container)) {
  throw "Scripts directory not found: $ScriptsDir"
}

function Quote-Arg {
  param([string]$Value)
  if ($Value -match '[\s"]') {
    return '"' + ($Value -replace '"', '\"') + '"'
  }
  return $Value
}

function Get-PkgRelativePath {
  param([string]$Path)
  $full = [System.IO.Path]::GetFullPath($Path)
  $root = [System.IO.Path]::GetFullPath($PkgRoot).TrimEnd('\') + '\'
  if ($full.StartsWith($root, [System.StringComparison]::OrdinalIgnoreCase)) {
    return $full.Substring($root.Length) -replace '\\', '/'
  }
  return $full
}

function Resolve-WolframScriptPath {
  param([string]$Explicit)
  $candidates = @()
  if ($Explicit) { $candidates += $Explicit }
  if ($env:WOLFRAMSCRIPT) { $candidates += $env:WOLFRAMSCRIPT }
  if ($env:WOLFRAM_SCRIPT) { $candidates += $env:WOLFRAM_SCRIPT }
  foreach ($pf in @($env:ProgramW6432, $env:ProgramFiles)) {
    if ($pf) {
      $candidates += (Join-Path $pf 'Wolfram Research\Mathematica\13.2\wolframscript.exe')
    }
  }
  $cmd = Get-Command 'wolframscript' -ErrorAction SilentlyContinue
  if ($cmd) { $candidates += $cmd.Source }
  foreach ($candidate in $candidates) {
    if ($candidate -and (Test-Path -LiteralPath $candidate -PathType Leaf)) {
      return (Resolve-Path -LiteralPath $candidate).Path
    }
  }
  return $null
}

$manifest = @(Import-Csv -LiteralPath $ManifestPath)

# ---------------------------------------------------------------------------
# Manifest integrity checks (frozen 58-islet cohort definition)
# ---------------------------------------------------------------------------
$expectedCohort = @{ GCG = 23; CYN = 17; ablation = 18 }
$expectedSubcohort = @{
  GCG_Finalized = 12; GCG_only3D = 11; CYN_IF = 10; CYN_only3D = 7; ablation = 18
}
$expectedFlags = @{ baseline40 = 40; if22 = 22; drug_gcg = 23; drug_cyn = 16; ablation18 = 18; fig4_primary = 39 }

if ($manifest.Count -ne 58) {
  throw "Manifest integrity error: expected 58 islets, found $($manifest.Count)."
}
foreach ($key in $expectedCohort.Keys) {
  $n = @($manifest | Where-Object { $_.cohort -eq $key }).Count
  if ($n -ne $expectedCohort[$key]) {
    throw "Manifest integrity error: cohort $key has $n rows, expected $($expectedCohort[$key])."
  }
}
foreach ($key in $expectedSubcohort.Keys) {
  $n = @($manifest | Where-Object { $_.subcohort -eq $key }).Count
  if ($n -ne $expectedSubcohort[$key]) {
    throw "Manifest integrity error: subcohort $key has $n rows, expected $($expectedSubcohort[$key])."
  }
}
foreach ($key in $expectedFlags.Keys) {
  $n = @($manifest | Where-Object { $_.$key -eq '1' }).Count
  if ($n -ne $expectedFlags[$key]) {
    throw "Manifest integrity error: flag $key has $n rows set to 1, expected $($expectedFlags[$key])."
  }
}
$m42 = @($manifest | Where-Object { $_.cohort -eq 'CYN' -and $_.islet -eq 'Islet_4_2' })
if ($m42.Count -ne 1) { throw "Manifest integrity error: CYN Islet_4_2 row missing or duplicated." }
if ($m42[0].baseline40 -ne '1' -or $m42[0].if22 -ne '1' -or $m42[0].drug_cyn -ne '0' -or $m42[0].fig4_primary -ne '0') {
  throw "Manifest integrity error: CYN Islet_4_2 must be baseline40=1, if22=1, drug_cyn=0, fig4_primary=0."
}
foreach ($row in $manifest) {
  $files = @($row.expected_output_files -split ';' | Where-Object { $_ -ne '' })
  if ($files.Count -ne [int]$row.expected_n_outputs) {
    throw "Manifest integrity error: $($row.cohort)/$($row.islet) expected_n_outputs=$($row.expected_n_outputs) but lists $($files.Count) files."
  }
  if ($row.main_WI_10G_sha256 -notmatch '^[0-9a-f]{64}$' -or $row.main_WI_second_sha256 -notmatch '^[0-9a-f]{64}$') {
    throw "Manifest integrity error: $($row.cohort)/$($row.islet) is missing expected main-WI SHA-256 values."
  }
  if (($files -notcontains $row.main_WI_10G_file) -or ($files -notcontains $row.main_WI_second_file)) {
    throw "Manifest integrity error: $($row.cohort)/$($row.islet) main WI files are not in expected_output_files."
  }
}

# ---------------------------------------------------------------------------
# Task selection
# ---------------------------------------------------------------------------
if ($Islet.Count -gt 0) {
  $Islet = @($Islet | ForEach-Object { $_ -split ',' } | ForEach-Object { $_.Trim() } | Where-Object { $_ -ne '' })
}

if ($Smoke) {
  if (($PSBoundParameters.ContainsKey('Cohort') -and $Cohort -ne 'all') -or $Islet.Count -gt 0) {
    throw "-Smoke cannot be combined with -Cohort or -Islet; smoke runs GCG Islet_1_1, CYN Islet_4_2 and ablation Islet_1_1."
  }
  $selected = @($manifest | Where-Object {
    ($_.cohort -eq 'GCG' -and $_.islet -eq 'Islet_1_1') -or
    ($_.cohort -eq 'CYN' -and $_.islet -eq 'Islet_4_2') -or
    ($_.cohort -eq 'ablation' -and $_.islet -eq 'Islet_1_1')
  })
  if (-not $PSBoundParameters.ContainsKey('OutRoot')) { $OutRoot = 'rerun_WIs_smoke' }
} else {
  $selected = $manifest
  if ($Cohort -ne 'all') {
    $selected = @($selected | Where-Object { $_.cohort -eq $Cohort })
  }
  if ($Islet.Count -gt 0) {
    $selected = @($selected | Where-Object { $Islet -contains $_.islet })
  }
}

if ($selected.Count -eq 0) {
  throw "No tasks matched the selection (Cohort=$Cohort, Islet=$($Islet -join ','), Smoke=$Smoke)."
}

if ([System.IO.Path]::IsPathRooted($OutRoot)) {
  $OutRootAbs = [System.IO.Path]::GetFullPath($OutRoot)
} else {
  $OutRootAbs = [System.IO.Path]::GetFullPath((Join-Path $PkgRoot $OutRoot))
}
$LogRoot = Join-Path $OutRootAbs '_logs'
$SummaryPath = Join-Path $LogRoot 'run_summary.csv'

$requiredBySubcohort = @{
  'GCG_Finalized' = @('normdata.mat', 'posi.mat', 'segtime.mat')
  'CYN_IF'        = @('normdata.mat', 'posi.mat', 'segtime.mat')
  'GCG_only3D'    = @('normdata.mat', 'posi.mat', 'segtime.mat', 'cell_meta.mat')
  'CYN_only3D'    = @('normdata.mat', 'posi.mat', 'segtime.mat', 'cell_meta.mat')
  'ablation'      = @('calcium.mat', 'position.mat', 'segtime.mat', 'cells.mat',
                      'segfeature\testmean10G1.mat', 'segfeature\testmean10Gabla.mat',
                      'segfeature\slowse10G1.mat', 'segfeature\slowse10Gabla.mat')
}

$tasks = @()
$order = 0
foreach ($row in $selected) {
  $order++
  $scriptPath = Join-Path $PkgRoot ($row.source_script -replace '/', '\')
  $rawDir = Join-Path $PkgRoot ($row.raw_dir -replace '/', '\')
  $outDir = Join-Path (Join-Path $OutRootAbs $row.cohort) $row.islet
  $expected = @($row.expected_output_files -split ';' | Where-Object { $_ -ne '' })
  $required = @($requiredBySubcohort[$row.subcohort])
  if ($row.subcohort -in @('GCG_Finalized', 'CYN_IF')) {
    $required += ($row.islet + '.mat')
  }
  $tasks += [pscustomobject]@{
    Order = $order
    Cohort = $row.cohort
    Subcohort = $row.subcohort
    Islet = $row.islet
    ManualName = $row.manual_figure_name
    ScriptRel = $row.source_script
    ScriptPath = $scriptPath
    RawDir = $rawDir
    RawGroupRoot = (Split-Path -Parent $rawDir)
    OutDir = $outDir
    OutCohortRoot = (Split-Path -Parent $outDir)
    ExpectedFiles = $expected
    RequiredInputs = $required
    MainWI10G = $row.main_WI_10G_file
    MainWISecond = $row.main_WI_second_file
    ExpectedSha10G = $row.main_WI_10G_sha256
    ExpectedShaSecond = $row.main_WI_second_sha256
  }
}

# ---------------------------------------------------------------------------
# Preflight: scripts and raw inputs
# ---------------------------------------------------------------------------
$preflightErrors = New-Object System.Collections.ArrayList
foreach ($task in $tasks) {
  if (-not (Test-Path -LiteralPath $task.ScriptPath -PathType Leaf)) {
    [void]$preflightErrors.Add("$($task.Cohort)/$($task.Islet): script missing: $($task.ScriptPath)")
  }
  if (-not (Test-Path -LiteralPath $task.RawDir -PathType Container)) {
    [void]$preflightErrors.Add("$($task.Cohort)/$($task.Islet): raw directory missing: $($task.RawDir)")
    continue
  }
  foreach ($requiredFile in $task.RequiredInputs) {
    $p = Join-Path $task.RawDir $requiredFile
    if (-not (Test-Path -LiteralPath $p -PathType Leaf)) {
      [void]$preflightErrors.Add("$($task.Cohort)/$($task.Islet): required raw input missing: $requiredFile")
    }
  }
  $nb = Join-Path $task.RawDir '3D all labeled analysis v4_0.nb'
  if (-not (Test-Path -LiteralPath $nb -PathType Leaf)) {
    [void]$preflightErrors.Add("$($task.Cohort)/$($task.Islet): analysis notebook missing: $nb")
  }
}
if ($preflightErrors.Count -gt 0) {
  $preflightErrors | ForEach-Object { Write-Host "PREFLIGHT ERROR: $_" }
  throw "Preflight failed with $($preflightErrors.Count) error(s); no Mathematica process was launched."
}

function Test-OutputsComplete {
  param($Task)
  foreach ($name in $Task.ExpectedFiles) {
    $p = Join-Path $Task.OutDir $name
    if (-not (Test-Path -LiteralPath $p -PathType Leaf)) { return $false }
    if ((Get-Item -LiteralPath $p).Length -le 0) { return $false }
  }
  return $true
}

function Get-MissingOutputs {
  param($Task)
  $missing = @()
  foreach ($name in $Task.ExpectedFiles) {
    $p = Join-Path $Task.OutDir $name
    if (-not (Test-Path -LiteralPath $p -PathType Leaf)) {
      $missing += $name
    } elseif ((Get-Item -LiteralPath $p).Length -le 0) {
      $missing += $name
    }
  }
  return $missing
}

function New-Result {
  param($Task, [string]$Status, $ExitCode, [double]$DurationSeconds, [string]$LogFile, [string]$ErrorFile)
  $missing = @(Get-MissingOutputs -Task $Task)
  $present = $Task.ExpectedFiles.Count - $missing.Count
  return [pscustomobject]@{
    Order = $Task.Order
    Cohort = $Task.Cohort
    Subcohort = $Task.Subcohort
    Islet = $Task.Islet
    ManualName = $Task.ManualName
    SourceScript = $Task.ScriptRel
    Status = $Status
    ExitCode = $ExitCode
    DurationSeconds = [math]::Round($DurationSeconds, 1)
    ExpectedOutputs = $Task.ExpectedFiles.Count
    PresentOutputs = $present
    MissingOutputs = ($missing -join ';')
    OutputDir = (Get-PkgRelativePath $Task.OutDir)
    LogFile = (Get-PkgRelativePath $LogFile)
    ErrorFile = (Get-PkgRelativePath $ErrorFile)
  }
}

if ($DryRun) {
  Write-Host "DRY RUN - no Mathematica process will be launched."
  Write-Host ("Package root: " + $PkgRoot)
  Write-Host ("Output root:  " + $OutRootAbs)
  Write-Host ("Selected:     " + $tasks.Count + " islet(s)")
  $tasks | Select-Object Cohort, Subcohort, Islet, ManualName, @{n='Expected';e={$_.ExpectedFiles.Count}}, @{n='OutputDir';e={Get-PkgRelativePath $_.OutDir}} |
    Format-Table -AutoSize | Out-String -Width 240 | Write-Host
  Write-Host "Preflight OK: scripts, notebooks and raw inputs are present for all selected islets."
  exit 0
}

$ws = Resolve-WolframScriptPath -Explicit $WolframScript
if (-not $ws) {
  throw "wolframscript.exe not found. Use -WolframScript or set the WOLFRAMSCRIPT environment variable (Mathematica 13.2.1 is required for byte-exact WI reproduction)."
}

if (-not $SkipVersionCheck) {
  # $VersionNumber only exposes major.minor (e.g. 13.2), so it cannot tell
  # 13.2.1 from 13.2.0.  $Version is a string such as
  # "13.2.1 for Microsoft Windows (64-bit) (January 27, 2023)".
  $versionOutput = (& $ws -code 'Print[$Version]' 2>&1 | Out-String)
  if ($versionOutput -match '(?m)^\s*(\d+\.\d+\.\d+)') {
    $version = $Matches[1]
  } else {
    throw "Could not determine the full Mathematica version from '$ws'. Output: $($versionOutput.Trim())"
  }
  if ($version -ne '13.2.1') {
    throw "Mathematica $version detected at $ws; this package requires Mathematica 13.2.1. Use -SkipVersionCheck only for a non-verification run."
  }
  Write-Host ("WolframScript: " + $ws + " (Mathematica " + $version + ")")
} else {
  Write-Host ("WolframScript: " + $ws + " (version check skipped)")
}

Write-Host ("Package root: " + $PkgRoot)
Write-Host ("Output root:  " + $OutRootAbs)
Write-Host ("Selected:     " + $tasks.Count + " islet(s); MaxParallel=" + $MaxParallel + "; TimeoutMinutes=" + $TimeoutMinutes)
Write-Host ""

# ---------------------------------------------------------------------------
# Prepare output/log directories and launch queue
# ---------------------------------------------------------------------------
if (-not (Test-Path -LiteralPath $LogRoot -PathType Container)) {
  New-Item -ItemType Directory -Force -Path $LogRoot | Out-Null
}
foreach ($task in $tasks) {
  $logDir = Join-Path $LogRoot $task.Cohort
  if (-not (Test-Path -LiteralPath $logDir -PathType Container)) {
    New-Item -ItemType Directory -Force -Path $logDir | Out-Null
  }
  if (-not (Test-Path -LiteralPath $task.OutDir -PathType Container)) {
    New-Item -ItemType Directory -Force -Path $task.OutDir | Out-Null
  }
}

$queue = New-Object System.Collections.Queue
foreach ($task in $tasks) { $queue.Enqueue($task) }
$running = New-Object System.Collections.ArrayList
$results = New-Object System.Collections.ArrayList
$runStarted = Get-Date

while ($queue.Count -gt 0 -or $running.Count -gt 0) {
  while ($running.Count -lt $MaxParallel -and $queue.Count -gt 0) {
    $task = $queue.Dequeue()
    $logFile = Join-Path (Join-Path $LogRoot $task.Cohort) ($task.Islet + '.log')
    $errFile = Join-Path (Join-Path $LogRoot $task.Cohort) ($task.Islet + '.err')

    if ($SkipExisting -and (Test-OutputsComplete -Task $task)) {
      $res = New-Result -Task $task -Status 'skipped' -ExitCode 0 -DurationSeconds 0 -LogFile $logFile -ErrorFile $errFile
      [void]$results.Add($res)
      Write-Host ("[skip] {0}/{1} - all expected outputs already present" -f $task.Cohort, $task.Islet)
      continue
    }

    $argList = @(
      '-file', (Quote-Arg $task.ScriptPath),
      (Quote-Arg $task.Islet),
      (Quote-Arg $task.RawGroupRoot),
      (Quote-Arg $task.OutCohortRoot)
    )
    $started = Get-Date
    try {
      $proc = Start-Process -FilePath $ws -ArgumentList $argList -WorkingDirectory $PkgRoot `
        -NoNewWindow -PassThru -RedirectStandardOutput $logFile -RedirectStandardError $errFile
      $null = $proc.Handle
      $state = [pscustomobject]@{
        Task = $task
        Proc = $proc
        Started = $started
        LogFile = $logFile
        ErrFile = $errFile
      }
      [void]$running.Add($state)
      Write-Host ("[launch] {0}/{1} pid={2}" -f $task.Cohort, $task.Islet, $proc.Id)
    } catch {
      $res = New-Result -Task $task -Status 'launch_failed' -ExitCode $null -DurationSeconds ((Get-Date) - $started).TotalSeconds -LogFile $logFile -ErrorFile $errFile
      [void]$results.Add($res)
      Write-Host ("[FAIL] {0}/{1} launch error: {2}" -f $task.Cohort, $task.Islet, $_.Exception.Message)
    }
  }

  if ($running.Count -eq 0) { continue }
  Start-Sleep -Seconds 2

  $still = New-Object System.Collections.ArrayList
  foreach ($state in $running) {
    $exited = $false
    try { $exited = $state.Proc.HasExited } catch { $exited = $true }
    if ($exited) {
      $exitCode = $null
      try { $exitCode = $state.Proc.ExitCode } catch { }
      $duration = ((Get-Date) - $state.Started).TotalSeconds
      if ($null -eq $exitCode) {
        $status = 'unknown_exit'
      } elseif ($exitCode -ne 0) {
        $status = 'failed'
      } else {
        $status = 'ok'
      }
      $res = New-Result -Task $state.Task -Status $status -ExitCode $exitCode -DurationSeconds $duration -LogFile $state.LogFile -ErrorFile $state.ErrFile
      if ($status -eq 'ok' -and $res.MissingOutputs) {
        $res.Status = 'missing_outputs'
        $status = 'missing_outputs'
      } elseif ($status -eq 'unknown_exit' -and $res.MissingOutputs) {
        $res.Status = 'missing_outputs'
        $status = 'missing_outputs'
      }
      [void]$results.Add($res)
      if ($res.Status -eq 'ok') {
        Write-Host ("[ok]   {0}/{1} {2}s ({3}/{4} outputs) exit={5}" -f $state.Task.Cohort, $state.Task.Islet, $res.DurationSeconds, $res.PresentOutputs, $res.ExpectedOutputs, $res.ExitCode)
      } else {
        Write-Host ("[FAIL] {0}/{1} status={2} exit={3} missing=[{4}] log={5}" -f $state.Task.Cohort, $state.Task.Islet, $res.Status, $res.ExitCode, $res.MissingOutputs, $state.LogFile)
      }
    } elseif ($TimeoutMinutes -gt 0 -and ((Get-Date) - $state.Started).TotalMinutes -gt $TimeoutMinutes) {
      try { & taskkill.exe /PID $state.Proc.Id /T /F 2>$null | Out-Null } catch { }
      try { Stop-Process -Id $state.Proc.Id -Force -ErrorAction SilentlyContinue } catch { }
      $duration = ((Get-Date) - $state.Started).TotalSeconds
      $res = New-Result -Task $state.Task -Status 'timeout' -ExitCode 'timeout' -DurationSeconds $duration -LogFile $state.LogFile -ErrorFile $state.ErrFile
      [void]$results.Add($res)
      Write-Host ("[FAIL] {0}/{1} timed out after {2} min; log={3}" -f $state.Task.Cohort, $state.Task.Islet, $TimeoutMinutes, $state.LogFile)
    } else {
      [void]$still.Add($state)
    }
  }
  $running = $still
}

$runFinished = Get-Date
$orderedResults = @($results | Sort-Object Order)
$orderedResults | Select-Object Order, Cohort, Subcohort, Islet, ManualName, SourceScript, Status, ExitCode, DurationSeconds,
  ExpectedOutputs, PresentOutputs, MissingOutputs, OutputDir, LogFile, ErrorFile |
  Export-Csv -LiteralPath $SummaryPath -NoTypeInformation -Encoding UTF8

$okCount = @($orderedResults | Where-Object { $_.Status -eq 'ok' }).Count
$skipCount = @($orderedResults | Where-Object { $_.Status -eq 'skipped' }).Count
$failResults = @($orderedResults | Where-Object { $_.Status -notin @('ok', 'skipped') })
$totalSeconds = [math]::Round(($runFinished - $runStarted).TotalSeconds, 1)

Write-Host ""
Write-Host ("Finished {0} islet(s) in {1}s: ok={2}, skipped={3}, failed/missing/timeout={4}" -f $tasks.Count, $totalSeconds, $okCount, $skipCount, $failResults.Count)
Write-Host ("Run summary: " + $SummaryPath)
Write-Host ("Outputs:     " + $OutRootAbs)
if ($Smoke) {
  Write-Host "Next: python raw_to_WI/compare_WIs.py --smoke"
  Write-Host "Then: python raw_to_WI/build_downstream_wis.py --smoke --verify"
} else {
  Write-Host "Next: python raw_to_WI/compare_WIs.py --generated-dir rerun_WIs"
  Write-Host "Then: python raw_to_WI/build_downstream_wis.py --verify (read-only; --apply is opt-in)"
}
if ($failResults.Count -gt 0) {
  $failResults | Select-Object Cohort, Islet, Status, ExitCode, MissingOutputs, LogFile | Format-Table -AutoSize | Out-String -Width 240 | Write-Host
  exit 1
}
exit 0
