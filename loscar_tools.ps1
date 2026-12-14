[CmdletBinding()]
param(
    [ValidateSet('Standard', 'FSH')]
    [string]$CodeVersion = 'Standard',
    [ValidateSet('', 'NADW', 'NPDW', 'Both')]
    [string]$Model = '',
    [ValidateSet('Circulation', 'SO')]
    [string]$InputMode = 'Circulation',
    [ValidateSet(0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2)]
    [double]$WeatherabilityEnd = 1.0,
    [ValidateSet(-0.2, -0.1, -0.05, 0.0, 0.05, 0.1, 0.2)]
    [double]$FshChange = 0.0,
    [ValidateSet(0, 1)]
    [int]$DynamicOcean = 1,
    [ValidateSet(0, 1)]
    [int]$BioPump = 1,
    [ValidateSet(1, 2, 3)]
    [int]$ConveyorStart = 3,
    [ValidateSet(1, 2, 3)]
    [int]$ConveyorTarget = 1,
    [ValidateSet(0.05, 0.1, 0.2)]
    [double]$ConveyorDegree = 0.05,
    [ValidateSet('', 'All', 'SupplementS7', 'SupplementS8')]
    [string]$ScenarioSet = '',
    [switch]$SmokeTest
)

$ErrorActionPreference = 'Stop'
$invariantCulture = [System.Globalization.CultureInfo]::InvariantCulture

function Format-InvariantNumber {
    param([double]$Value)
    return $Value.ToString('0.############', $invariantCulture)
}

function Get-ConditionFolderName {
    param(
        [double]$WeatherabilityEnd,
        [double]$FshChange,
        [double]$ConveyorDegree
    )
    $weather = $WeatherabilityEnd.ToString('0.0##', $invariantCulture)
    $fshPercent = ($FshChange * 100.0).ToString('0.##', $invariantCulture)
    $conveyorPercent = ($ConveyorDegree * 100.0).ToString('0.##', $invariantCulture)
    return ('W{0}-F{1}-PP-{2}%' -f $weather, $fshPercent, $conveyorPercent)
}

function New-ReviewerInput {
    [CmdletBinding()]
    param(
        [Parameter(Mandatory = $true)][string]$TemplatePath,
        [Parameter(Mandatory = $true)][string]$OutputPath,
        [Parameter(Mandatory = $true)][double]$WeatherabilityEnd,
        [Parameter(Mandatory = $true)][double]$FshBaseline,
        [Parameter(Mandatory = $true)][double]$FshChange,
        [int]$DynamicOcean = 1,
        [int]$BioPump = 1,
        [Parameter(Mandatory = $true)][int]$ConveyorStart,
        [Parameter(Mandatory = $true)][int]$ConveyorTarget,
        [Parameter(Mandatory = $true)][double]$ConveyorDegree,
        [Nullable[double]]$InitialPco2,
        [Nullable[double]]$FinalTime,
        [Nullable[int]]$OutputCount
    )

    if (-not (Test-Path -LiteralPath $TemplatePath)) {
        throw "Input template not found: $TemplatePath"
    }

    $controlledParameters = 'KWEND|FSHCHG|DYNOCN|BIOPUMP|CONVST|CONVEND|CONVDEG'
    $lines = New-Object System.Collections.Generic.List[string]
    foreach ($line in [System.IO.File]::ReadAllLines($TemplatePath)) {
        if ($line -match ('^\s*(?:' + $controlledParameters + ')\s+')) {
            continue
        }
        if ($line -match '^\s*FSHLF\s+') {
            $lines.Add(('FSHLF   ' + (Format-InvariantNumber $FshBaseline)))
            continue
        }
        if ($PSBoundParameters.ContainsKey('FinalTime') -and $line -match '^\s*TFINAL\s+') {
            $lines.Add(('TFINAL  ' + (Format-InvariantNumber $FinalTime)))
            continue
        }
        if ($PSBoundParameters.ContainsKey('InitialPco2') -and $line -match '^\s*PCO2SI\s+') {
            $lines.Add(('PCO2SI ' + (Format-InvariantNumber $InitialPco2)))
            continue
        }
        if ($PSBoundParameters.ContainsKey('OutputCount') -and $line -match '^\s*KMAX\s+') {
            $lines.Add(('KMAX    ' + $OutputCount))
            continue
        }
        $lines.Add($line)
    }

    $lines.Add('')
    $lines.Add('# Experiment controls')
    $lines.Add(('KWEND   ' + (Format-InvariantNumber $WeatherabilityEnd)))
    $lines.Add(('FSHCHG  ' + (Format-InvariantNumber $FshChange)))
    $lines.Add(('DYNOCN  ' + $DynamicOcean))
    $lines.Add(('BIOPUMP ' + $BioPump))
    $lines.Add(('CONVST  ' + $ConveyorStart))
    $lines.Add(('CONVEND ' + $ConveyorTarget))
    $lines.Add(('CONVDEG ' + (Format-InvariantNumber $ConveyorDegree)))

    $outputDirectory = Split-Path -Parent $OutputPath
    if ($outputDirectory -and -not (Test-Path -LiteralPath $outputDirectory)) {
        New-Item -ItemType Directory -Path $outputDirectory | Out-Null
    }
    [System.IO.File]::WriteAllLines($OutputPath, $lines, [System.Text.Encoding]::ASCII)
}

function Read-NumericSeries {
    param([Parameter(Mandatory = $true)][string]$Path)

    if (-not (Test-Path -LiteralPath $Path)) {
        throw "Required model output not found: $Path"
    }

    $values = New-Object System.Collections.Generic.List[double]
    foreach ($line in [System.IO.File]::ReadAllLines($Path)) {
        $trimmed = $line.Trim()
        if ($trimmed.Length -gt 0) {
            $values.Add([double]::Parse($trimmed, $invariantCulture))
        }
    }
    return ,$values.ToArray()
}

function Build-ScenarioExecutable {
    [CmdletBinding()]
    param(
        [Parameter(Mandatory = $true)][string]$ModelDirectory,
        [Parameter(Mandatory = $true)][string]$BuildDirectory,
        [Parameter(Mandatory = $true)][double]$WeatherabilityEnd,
        [Parameter(Mandatory = $true)][double]$FshBaseline,
        [Parameter(Mandatory = $true)][double]$FshChange,
        [Parameter(Mandatory = $true)][int]$DynamicOcean,
        [Parameter(Mandatory = $true)][int]$BioPump,
        [Parameter(Mandatory = $true)][int]$PolarAmplification,
        [Parameter(Mandatory = $true)][double]$TransitionEnd,
        [Parameter(Mandatory = $true)][int]$ConveyorStart,
        [Parameter(Mandatory = $true)][int]$ConveyorTarget,
        [Parameter(Mandatory = $true)][double]$ConveyorDegree
    )

    $make = Get-Command make.exe -ErrorAction SilentlyContinue
    if (-not $make) {
        throw 'Scenario compilation requires make.exe and gcc.exe on PATH. Install the bundled Windows build tools or compile the model directories before running.'
    }
    if (Test-Path -LiteralPath $BuildDirectory) {
        Remove-Item -LiteralPath $BuildDirectory -Recurse -Force
    }
    New-Item -ItemType Directory -Path $BuildDirectory -Force | Out-Null
    Copy-Item -LiteralPath (Join-Path $ModelDirectory 'Makefile') -Destination $BuildDirectory
    Get-ChildItem -LiteralPath $ModelDirectory -File | Where-Object { $_.Extension -in @('.c', '.h') } | Copy-Item -Destination $BuildDirectory

    # FSHLF in the input remains the initial baseline; only the compiled
    # evolution endpoint is offset relative to that input value.
    $fshEnd = $FshBaseline * (1.0 + $FshChange)
    $sourceFiles = Get-ChildItem -LiteralPath $BuildDirectory -File -Include '*.c', '*.h'
    foreach ($sourceFile in $sourceFiles) {
        $text = [System.IO.File]::ReadAllText($sourceFile.FullName)
        $text = [regex]::Replace($text, 'const double KW_END_VALUE\s*=\s*[^;]+;', ('const double KW_END_VALUE = {0};' -f (Format-InvariantNumber $WeatherabilityEnd)))
        $text = [regex]::Replace($text, 'const double KW_EVOLUTION_DURATION\s*=\s*[^;]+;', ('const double KW_EVOLUTION_DURATION = {0};' -f (Format-InvariantNumber $TransitionEnd)))
        # Weatherability evolution is active whenever the scenario endpoint differs from 1.00.
        $weatherabilityEnabled = if ([math]::Abs($WeatherabilityEnd - 1.0) -gt 1.0e-12) { 1 } else { 0 }
        $text = [regex]::Replace($text, 'const int WEATHERABILITY_EVOLUTION_ENABLED\s*=\s*[^;]+;', ('const int WEATHERABILITY_EVOLUTION_ENABLED = {0};' -f $weatherabilityEnabled))
        $text = [regex]::Replace($text, 'const int DYNAMIC_OCEAN_ENABLED\s*=\s*[^;]+;', ('const int DYNAMIC_OCEAN_ENABLED = {0};' -f $DynamicOcean))
        $text = [regex]::Replace($text, 'const int BIO_PUMP_TEMP_FEEDBACK\s*=\s*[^;]+;', ('const int BIO_PUMP_TEMP_FEEDBACK = {0};' -f $BioPump))
        $text = [regex]::Replace($text, 'const int POLAR_AMPLIFICATION\s*=\s*[^;]+;', ('const int POLAR_AMPLIFICATION = {0};' -f $PolarAmplification))
        $text = [regex]::Replace($text, 'const double FSH_END_VALUE\s*=\s*[^;]+;', ('const double FSH_END_VALUE = {0};' -f (Format-InvariantNumber $fshEnd)))
        $text = [regex]::Replace($text, 'const double FSH_TRANSITION_DURATION\s*=\s*[^;]+;', ('const double FSH_TRANSITION_DURATION = {0};' -f (Format-InvariantNumber $TransitionEnd)))
        # Enable FSHLF evolution only when this scenario requests a non-zero change.
        $fshTransitionEnabled = if ([math]::Abs($FshChange) -gt 1.0e-12) { 1 } else { 0 }
        $text = [regex]::Replace($text, 'const int FSH_TRANSITION_ENABLED\s*=\s*[^;]+;', ('const int FSH_TRANSITION_ENABLED = {0};' -f $fshTransitionEnabled))
        $text = [regex]::Replace($text, 'const double CONVEYOR_TRANSITION_DEGREE\s*=\s*[^;]+;', ('const double CONVEYOR_TRANSITION_DEGREE = {0};' -f (Format-InvariantNumber $ConveyorDegree)))
        if ($sourceFile.Name -eq 'initfree.c') {
            $text = [regex]::Replace($text, 'fconv1\s*=\s*\d+;', ('fconv1 = {0};' -f $ConveyorStart))
            $text = [regex]::Replace($text, 'fconv2\s*=\s*\d+;', ('fconv2 = {0};' -f $ConveyorTarget))
            $text = [regex]::Replace($text, 't_trans_start\s*=\s*[^;]+;', 't_trans_start = 0;')
            $text = [regex]::Replace($text, 't_trans_end\s*=\s*[^;]+;', ('t_trans_end = {0};' -f (Format-InvariantNumber $TransitionEnd)))
        }
        [System.IO.File]::WriteAllText($sourceFile.FullName, $text, [System.Text.Encoding]::ASCII)
    }

    Push-Location $BuildDirectory
    try {
        $output = & $make.Source -B loscar WINDIR=1 'CFLAGS=-c -fcommon -std=gnu99' 2>&1 | Out-String
        if ($LASTEXITCODE -ne 0 -or -not (Test-Path -LiteralPath (Join-Path $BuildDirectory 'loscar.exe'))) {
            [System.IO.File]::WriteAllText((Join-Path $BuildDirectory 'build.log'), $output, [System.Text.Encoding]::UTF8)
            throw "Scenario compilation failed. Build log: $(Join-Path $BuildDirectory 'build.log')"
        }
        [System.IO.File]::WriteAllText((Join-Path $BuildDirectory 'build.log'), $output, [System.Text.Encoding]::UTF8)
    }
    finally {
        Pop-Location
    }
    return (Join-Path $BuildDirectory 'loscar.exe')
}

function Invoke-ReviewerModel {
    [CmdletBinding()]
    param(
        [Parameter(Mandatory = $true)][ValidateSet('NADW', 'NPDW')][string]$Name,
        [Parameter(Mandatory = $true)][string]$ModelDirectory,
        [Parameter(Mandatory = $true)][string]$TemplateName,
        [Parameter(Mandatory = $true)][string]$RunDirectory,
        [Parameter(Mandatory = $true)][double]$WeatherabilityEnd,
        [Parameter(Mandatory = $true)][double]$FshChange,
        [int]$DynamicOcean = 1,
        [int]$BioPump = 1,
        [Parameter(Mandatory = $true)][int]$ConveyorStart,
        [Parameter(Mandatory = $true)][int]$ConveyorTarget,
        [Parameter(Mandatory = $true)][double]$ConveyorDegree,
        [double]$InitialPco2 = 500.0,
        [double]$FinalTime = 1000000.0,
        [int]$OutputCount = 1000,
        [switch]$SmokeTest
    )

    $templatePath = Join-Path $ModelDirectory $TemplateName

    New-Item -ItemType Directory -Path $RunDirectory -Force | Out-Null
    Copy-Item -LiteralPath (Join-Path $ModelDirectory 'dat') -Destination $RunDirectory -Recurse -Force

    $baseline = 2.5
    if ($Name -eq 'NPDW') {
        $baseline = 4.5
    }

    $inputPath = Join-Path $RunDirectory 'model_run.inp'
    $inputArguments = @{
        TemplatePath = $templatePath
        OutputPath = $inputPath
        WeatherabilityEnd = $WeatherabilityEnd
        FshBaseline = $baseline
        FshChange = $FshChange
        DynamicOcean = $DynamicOcean
        BioPump = $BioPump
        ConveyorStart = $ConveyorStart
        ConveyorTarget = $ConveyorTarget
        ConveyorDegree = $ConveyorDegree
        InitialPco2 = $InitialPco2
    }
    if ($SmokeTest) {
        $inputArguments.FinalTime = 200.0
        $inputArguments.OutputCount = 20
    } else {
        $inputArguments.FinalTime = $FinalTime
        $inputArguments.OutputCount = $OutputCount
    }
    New-ReviewerInput @inputArguments

    $executablePath = Build-ScenarioExecutable -ModelDirectory $ModelDirectory `
        -BuildDirectory (Join-Path $RunDirectory 'build') `
        -WeatherabilityEnd $WeatherabilityEnd -FshBaseline $baseline -FshChange $FshChange `
        -DynamicOcean $DynamicOcean -BioPump $BioPump -ConveyorStart $ConveyorStart `
        -PolarAmplification ([int]($DynamicOcean -eq 1 -and $BioPump -eq 1)) `
        -TransitionEnd $FinalTime -ConveyorTarget $ConveyorTarget -ConveyorDegree $ConveyorDegree

    $summary = @(
        "Model=$Name"
        "Template=$TemplateName"
        "WeatherabilityEnd=$(Format-InvariantNumber $WeatherabilityEnd)"
        "FshBaseline=$(Format-InvariantNumber $baseline)"
        "FshEndValue=$(Format-InvariantNumber ($baseline * (1.0 + $FshChange)))"
        "FshChange=$(Format-InvariantNumber $FshChange)"
        "DynamicOcean=$DynamicOcean"
        "BioPump=$BioPump"
        "ConveyorStart=$ConveyorStart"
        "ConveyorTarget=$ConveyorTarget"
        "ConveyorDegree=$(Format-InvariantNumber $ConveyorDegree)"
        "InitialPco2=$(Format-InvariantNumber $InitialPco2)"
    )
    [System.IO.File]::WriteAllLines((Join-Path $RunDirectory 'run_parameters.txt'), $summary, [System.Text.Encoding]::ASCII)

    $logPath = Join-Path $RunDirectory 'model.log'
    $stdoutPath = Join-Path $RunDirectory 'model.stdout.log'
    $stderrPath = Join-Path $RunDirectory 'model.stderr.log'
    $process = Start-Process -FilePath $executablePath -ArgumentList @('model_run.inp') `
        -WorkingDirectory $RunDirectory -RedirectStandardOutput $stdoutPath `
        -RedirectStandardError $stderrPath -NoNewWindow -Wait -PassThru
    $exitCode = $process.ExitCode
    $logLines = New-Object System.Collections.Generic.List[string]
    if (Test-Path -LiteralPath $stdoutPath) {
        $logLines.AddRange([string[]][System.IO.File]::ReadAllLines($stdoutPath))
    }
    if (Test-Path -LiteralPath $stderrPath) {
        $logLines.AddRange([string[]][System.IO.File]::ReadAllLines($stderrPath))
    }
    [System.IO.File]::WriteAllLines($logPath, $logLines, [System.Text.Encoding]::UTF8)

    if ($exitCode -ne 0) {
        throw "$Name model failed with exit code $exitCode. Log: $logPath"
    }

    foreach ($requiredOutput in @('tmv.dat', 'pco2a.dat', 'ccda.dat', 'ccdi.dat', 'ccdp.dat')) {
        if (-not (Test-Path -LiteralPath (Join-Path $RunDirectory $requiredOutput))) {
            throw "$Name model did not create $requiredOutput. Log: $logPath"
        }
    }

    return @{ Name = $Name; Directory = $RunDirectory }
}

function Add-SvgPolyline {
    param(
        [System.Text.StringBuilder]$Builder,
        [double[]]$XValues,
        [double[]]$YValues,
        [scriptblock]$MapX,
        [scriptblock]$MapY,
        [string]$Color,
        [string]$Dash = ''
    )

    $points = New-Object System.Collections.Generic.List[string]
    for ($index = 0; $index -lt $XValues.Count; $index++) {
        $x = & $MapX $XValues[$index]
        $y = & $MapY $YValues[$index]
        $points.Add(('{0:0.00},{1:0.00}' -f $x, $y))
    }
    $dashAttribute = ''
    if ($Dash) {
        $dashAttribute = " stroke-dasharray=`"$Dash`""
    }
    [void]$Builder.AppendLine("<polyline points=`"$($points -join ' ')`" fill=`"none`" stroke=`"$Color`" stroke-width=`"2.2`"$dashAttribute />")
}

function New-LoscarSvg {
    [CmdletBinding()]
    param(
        [Parameter(Mandatory = $true)][array]$Runs,
        [Parameter(Mandatory = $true)][string]$OutputPath
    )

    if ($Runs.Count -eq 0) {
        throw 'No successful model runs were provided for plotting.'
    }

    $series = @()
    foreach ($run in $Runs) {
        $directory = $run.Directory
        $time = Read-NumericSeries (Join-Path $directory 'tmv.dat')
        $pco2 = Read-NumericSeries (Join-Path $directory 'pco2a.dat')
        $atlantic = Read-NumericSeries (Join-Path $directory 'ccda.dat')
        $indian = Read-NumericSeries (Join-Path $directory 'ccdi.dat')
        $pacific = Read-NumericSeries (Join-Path $directory 'ccdp.dat')
        $lengths = @($time.Count, $pco2.Count, $atlantic.Count, $indian.Count, $pacific.Count) | Select-Object -Unique
        if ($lengths.Count -ne 1 -or $time.Count -lt 2) {
            throw "Output length mismatch or insufficient data in $directory"
        }
        $series += @{
            Name = $run.Name
            Time = $time
            Pco2 = $pco2
            Atlantic = $atlantic
            Indian = $indian
            Pacific = $pacific
        }
    }

    $allTime = @($series | ForEach-Object { $_.Time })
    $allPco2 = @($series | ForEach-Object { $_.Pco2 })
    $allCcd = @($series | ForEach-Object { $_.Atlantic; $_.Indian; $_.Pacific })
    $xMin = ($allTime | Measure-Object -Minimum).Minimum
    $xMax = ($allTime | Measure-Object -Maximum).Maximum
    $pMin = ($allPco2 | Measure-Object -Minimum).Minimum
    $pMax = ($allPco2 | Measure-Object -Maximum).Maximum
    $cMin = ($allCcd | Measure-Object -Minimum).Minimum
    $cMax = ($allCcd | Measure-Object -Maximum).Maximum
    if ($xMax -eq $xMin) { $xMax = $xMin + 1.0 }
    if ($pMax -eq $pMin) { $pMax = $pMin + 1.0 }
    if ($cMax -eq $cMin) { $cMax = $cMin + 1.0 }

    $left = 95.0
    $right = 1140.0
    $panelWidth = $right - $left
    $pTop = 70.0
    $pBottom = 335.0
    $cTop = 455.0
    $cBottom = 720.0
    $mapX = { param($value) $left + (($value - $xMin) / ($xMax - $xMin)) * $panelWidth }
    $mapP = { param($value) $pBottom - (($value - $pMin) / ($pMax - $pMin)) * ($pBottom - $pTop) }
    $mapC = { param($value) $cTop + (($value - $cMin) / ($cMax - $cMin)) * ($cBottom - $cTop) }

    $builder = New-Object System.Text.StringBuilder
    [void]$builder.AppendLine('<?xml version="1.0" encoding="UTF-8"?>')
    [void]$builder.AppendLine('<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="800" viewBox="0 0 1200 800">')
    [void]$builder.AppendLine('<rect width="1200" height="800" fill="#ffffff" />')
    [void]$builder.AppendLine('<style>text{font-family:Segoe UI,Arial,sans-serif;fill:#1f2933}.title{font-size:20px;font-weight:600}.axis{font-size:13px}.legend{font-size:13px}.grid{stroke:#d9dee5;stroke-width:1}.frame{stroke:#52606d;stroke-width:1.2;fill:none}</style>')
    [void]$builder.AppendLine('<text x="95" y="38" class="title">Atmospheric CO2</text>')
    [void]$builder.AppendLine('<text x="95" y="423" class="title">CCD evolution</text>')
    [void]$builder.AppendLine("<rect x=`"$left`" y=`"$pTop`" width=`"$panelWidth`" height=`"$($pBottom-$pTop)`" class=`"frame`" />")
    [void]$builder.AppendLine("<rect x=`"$left`" y=`"$cTop`" width=`"$panelWidth`" height=`"$($cBottom-$cTop)`" class=`"frame`" />")

    for ($tick = 0; $tick -le 4; $tick++) {
        $fraction = $tick / 4.0
        $x = $left + $fraction * $panelWidth
        $timeLabel = $xMin + $fraction * ($xMax - $xMin)
        [void]$builder.AppendLine("<line x1=`"$x`" y1=`"$pTop`" x2=`"$x`" y2=`"$pBottom`" class=`"grid`" />")
        [void]$builder.AppendLine("<line x1=`"$x`" y1=`"$cTop`" x2=`"$x`" y2=`"$cBottom`" class=`"grid`" />")
        [void]$builder.AppendLine(('<text x="{0:0.0}" y="748" text-anchor="middle" class="axis">{1:0}</text>' -f $x, $timeLabel))
    }
    [void]$builder.AppendLine('<text x="618" y="778" text-anchor="middle" class="axis">Model time (years)</text>')
    [void]$builder.AppendLine('<text x="24" y="205" transform="rotate(-90 24 205)" text-anchor="middle" class="axis">Atmospheric pCO2 (ppmv)</text>')
    [void]$builder.AppendLine('<text x="24" y="588" transform="rotate(-90 24 588)" text-anchor="middle" class="axis">CCD depth (m)</text>')
    [void]$builder.AppendLine(('<text x="84" y="75" text-anchor="end" class="axis">{0:0.##}</text>' -f $pMax))
    [void]$builder.AppendLine(('<text x="84" y="335" text-anchor="end" class="axis">{0:0.##}</text>' -f $pMin))
    [void]$builder.AppendLine(('<text x="84" y="460" text-anchor="end" class="axis">{0:0.##}</text>' -f $cMin))
    [void]$builder.AppendLine(('<text x="84" y="720" text-anchor="end" class="axis">{0:0.##}</text>' -f $cMax))

    foreach ($item in $series) {
        $dash = ''
        $pco2Color = '#005f73'
        if ($item.Name -eq 'NPDW') {
            $dash = '9 6'
            $pco2Color = '#9b2226'
        }
        Add-SvgPolyline $builder $item.Time $item.Pco2 $mapX $mapP $pco2Color $dash
        Add-SvgPolyline $builder $item.Time $item.Atlantic $mapX $mapC '#0072b2' $dash
        Add-SvgPolyline $builder $item.Time $item.Indian $mapX $mapC '#009e73' $dash
        Add-SvgPolyline $builder $item.Time $item.Pacific $mapX $mapC '#d55e00' $dash
    }

    $modelNames = @($series | ForEach-Object { $_.Name })
    $modelLegendX = 760
    if ($modelNames -contains 'NADW') {
        [void]$builder.AppendLine("<line x1=`"$modelLegendX`" y1=`"34`" x2=`"$($modelLegendX + 35)`" y2=`"34`" stroke=`"#005f73`" stroke-width=`"2.2`" /><text x=`"$($modelLegendX + 42)`" y=`"39`" class=`"legend`">NADW</text>")
        $modelLegendX += 120
    }
    if ($modelNames -contains 'NPDW') {
        [void]$builder.AppendLine("<line x1=`"$modelLegendX`" y1=`"34`" x2=`"$($modelLegendX + 35)`" y2=`"34`" stroke=`"#9b2226`" stroke-width=`"2.2`" stroke-dasharray=`"9 6`" /><text x=`"$($modelLegendX + 42)`" y=`"39`" class=`"legend`">NPDW</text>")
    }
    [void]$builder.AppendLine('<line x1="710" y1="417" x2="745" y2="417" stroke="#0072b2" stroke-width="2.2" /><text x="752" y="422" class="legend">Atlantic</text>')
    [void]$builder.AppendLine('<line x1="830" y1="417" x2="865" y2="417" stroke="#009e73" stroke-width="2.2" /><text x="872" y="422" class="legend">Indian</text>')
    [void]$builder.AppendLine('<line x1="930" y1="417" x2="965" y2="417" stroke="#d55e00" stroke-width="2.2" /><text x="972" y="422" class="legend">Pacific</text>')
    [void]$builder.AppendLine('</svg>')

    $outputDirectory = Split-Path -Parent $OutputPath
    if ($outputDirectory -and -not (Test-Path -LiteralPath $outputDirectory)) {
        New-Item -ItemType Directory -Path $outputDirectory | Out-Null
    }
    [System.IO.File]::WriteAllText($OutputPath, $builder.ToString(), [System.Text.Encoding]::UTF8)
}

function Read-MenuChoice {
    param(
        [string]$Title,
        [string[]]$Options,
        [int]$Default = 1
    )

    while ($true) {
        Write-Host "`n$Title"
        for ($index = 0; $index -lt $Options.Count; $index++) {
            Write-Host ("  {0}. {1}" -f ($index + 1), $Options[$index])
        }
        $answer = Read-Host "Select [$Default]"
        if ([string]::IsNullOrWhiteSpace($answer)) {
            return $Default
        }
        $choice = 0
        if ([int]::TryParse($answer, [ref]$choice) -and $choice -ge 1 -and $choice -le $Options.Count) {
            return $choice
        }
        Write-Host 'Invalid choice. Try again.' -ForegroundColor Yellow
    }
}

function New-LoscarSummarySvg {
    [CmdletBinding()]
    param(
        [Parameter(Mandatory = $true)][array]$Runs,
        [Parameter(Mandatory = $true)][string]$OutputPath,
        [string]$Title = ''
    )

    if ($Runs.Count -eq 0) {
        throw 'No successful model runs were provided for summary plotting.'
    }

    $records = @()
    foreach ($run in $Runs) {
        $time = Read-NumericSeries (Join-Path $run.Directory 'tmv.dat')
        $pco2 = Read-NumericSeries (Join-Path $run.Directory 'pco2a.dat')
        $atlantic = Read-NumericSeries (Join-Path $run.Directory 'ccda.dat')
        $pacific = Read-NumericSeries (Join-Path $run.Directory 'ccdp.dat')
        if ($time.Count -lt 2 -or $pco2.Count -ne $time.Count -or $atlantic.Count -ne $time.Count -or $pacific.Count -ne $time.Count) {
            throw "Insufficient output data for summary plot in $($run.Directory)"
        }
        $records += [pscustomobject]@{
            Name = $run.Name
            Time = @($time | ForEach-Object { $_ / 1000.0 })
            Co2 = @($pco2 | ForEach-Object { $_ - $pco2[0] })
            Atlantic = @($atlantic | ForEach-Object { $_ - $atlantic[0] })
            Pacific = @($pacific | ForEach-Object { $_ - $pacific[0] })
        }
    }

    $fmt = { param([double]$Value) $Value.ToString('0.##', $invariantCulture) }
    $xMax = (($records | ForEach-Object { $_.Time[-1] }) | Measure-Object -Maximum).Maximum
    $ranges = @()
    foreach ($field in @('Co2', 'Pacific', 'Atlantic')) {
        $values = @($records | ForEach-Object { $_.$field | ForEach-Object { $_ } })
        $maxAbs = (($values | ForEach-Object { [math]::Abs([double]$_) }) | Measure-Object -Maximum).Maximum
        if (-not $maxAbs -or $maxAbs -lt 1.0) { $maxAbs = 1.0 }
        $ranges += $maxAbs
    }
    $left = 80.0; $mainRight = 585.0; $sideLeft = 675.0; $right = 1160.0
    $mainTop = 75.0; $mainBottom = 520.0; $sideTop = 75.0; $sideMid = 285.0; $sideBottom = 520.0
    $mapX = { param($value, $x0, $x1) $x0 + ($value / $xMax) * ($x1 - $x0) }
    $mapY = { param($value, $top, $bottom, $maxAbs) $top + ($bottom - $top) / 2.0 - ($value / $maxAbs) * (($bottom - $top) / 2.0) }

    $builder = New-Object System.Text.StringBuilder
    [void]$builder.AppendLine('<?xml version="1.0" encoding="UTF-8"?>')
    [void]$builder.AppendLine('<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="600" viewBox="0 0 1200 600">')
    [void]$builder.AppendLine('<rect width="1200" height="600" fill="#ffffff" />')
    [void]$builder.AppendLine('<style>text{font-family:Segoe UI,Arial,sans-serif;fill:#1f2933}.title{font-size:18px;font-weight:600}.axis{font-size:12px}.legend{font-size:11px}.grid{stroke:#d9dee5;stroke-width:1}.frame{stroke:#52606d;stroke-width:1;fill:none}.zero{stroke:#7b8794;stroke-width:1}.curve{fill:none;stroke-width:2.2}</style>')
    if (-not [string]::IsNullOrWhiteSpace($Title)) {
        [void]$builder.AppendLine((('<text x="600" y="20" text-anchor="middle" class="title">{0}</text>' -f $Title)))
    }
    [void]$builder.AppendLine('<text x="80" y="42" class="title">Atmospheric CO2 relative change</text>')
    [void]$builder.AppendLine('<text x="675" y="42" class="title">Pacific CCD relative change</text>')
    [void]$builder.AppendLine('<text x="675" y="315" class="title">Atlantic CCD relative change</text>')
    $panels = @(
        [pscustomobject]@{ X0=$left; X1=$mainRight; Top=$mainTop; Bottom=$mainBottom; MaxAbs=$ranges[0]; Field='Co2' }
        [pscustomobject]@{ X0=$sideLeft; X1=$right; Top=$sideTop; Bottom=$sideMid; MaxAbs=$ranges[1]; Field='Pacific' }
        [pscustomobject]@{ X0=$sideLeft; X1=$right; Top=($sideMid + 35); Bottom=$sideBottom; MaxAbs=$ranges[2]; Field='Atlantic' }
    )
    foreach ($panel in $panels) {
        $x0=$panel.X0; $x1=$panel.X1; $top=$panel.Top; $bottom=$panel.Bottom; $maxAbs=$panel.MaxAbs
        $zeroY = ($top + $bottom) / 2.0
        [void]$builder.AppendLine("<rect x=`"$x0`" y=`"$top`" width=`"$($x1-$x0)`" height=`"$($bottom-$top)`" class=`"frame`" />")
        [void]$builder.AppendLine("<line x1=`"$x0`" y1=`"$zeroY`" x2=`"$x1`" y2=`"$zeroY`" class=`"zero`" />")
        foreach ($tick in 0..4) { $x = & $mapX ($xMax*$tick/4.0) $x0 $x1; [void]$builder.AppendLine("<line x1=`"$x`" y1=`"$top`" x2=`"$x`" y2=`"$bottom`" class=`"grid`" />") }
        [void]$builder.AppendLine(('<text x="{0}" y="{1}" text-anchor="end" class="axis">+{2}</text>' -f ($x0-8), ($top+12), (& $fmt $maxAbs)))
        [void]$builder.AppendLine(('<text x="{0}" y="{1}" text-anchor="end" class="axis">-{2}</text>' -f ($x0-8), ($bottom-2), (& $fmt $maxAbs)))
    }
    foreach ($tick in 0..4) { $label = $xMax*$tick/4.0; $x = & $mapX $label $left $mainRight; [void]$builder.AppendLine(('<text x="{0}" y="{1}" text-anchor="middle" class="axis">{2}</text>' -f $x, ($mainBottom+22), (& $fmt $label))) }
    [void]$builder.AppendLine('<text x="333" y="575" text-anchor="middle" class="axis">Time (kyr)</text>')
    [void]$builder.AppendLine('<text x="24" y="300" transform="rotate(-90 24 300)" text-anchor="middle" class="axis">Change from initial value</text>')
    $palette = @('#1f4e79','#5b9bd5','#70ad47','#ed7d31','#8064a2','#264478','#9e480e','#636363','#4472c4','#a5a5a5','#255e91','#997300')
    for ($index=0; $index -lt $records.Count; $index++) {
        $record=$records[$index]; $color=$palette[$index % $palette.Count]; $dash=''
        if ($record.Name -match 'NPDW') { $dash=' stroke-dasharray="7 5"' }
        foreach ($panel in $panels) {
            $field=$panel.Field; $points=New-Object System.Collections.Generic.List[string]
            for ($j=0; $j -lt $record.Time.Count; $j++) { $x=& $mapX ($record.Time[$j]) $panel.X0 $panel.X1; $y=& $mapY (($record.$field)[$j]) $panel.Top $panel.Bottom $panel.MaxAbs; $points.Add(('{0:0.##},{1:0.##}' -f $x,$y)) }
            [void]$builder.AppendLine(('<polyline points="{0}" class="curve" stroke="{1}"{2} />' -f ($points -join ' '),$color,$dash))
        }
        $legendX=80 + ($index % 6) * 170; $legendY=555 + [math]::Floor($index/6)*16
        [void]$builder.AppendLine(('<line x1="{0}" y1="{1}" x2="{2}" y2="{1}" stroke="{3}" stroke-width="2.2"{4} /><text x="{5}" y="{6}" class="legend">{7}</text>' -f $legendX,$legendY,($legendX+22),$color,$dash,($legendX+28),($legendY+4),$record.Name))
    }
    [void]$builder.AppendLine('<text x="675" y="575" class="axis">Relative change = value(t) - value(0); endpoint labels are omitted.</text>')
    [void]$builder.AppendLine('</svg>')

    $outputDirectory = Split-Path -Parent $OutputPath
    if ($outputDirectory -and -not (Test-Path -LiteralPath $outputDirectory)) {
        New-Item -ItemType Directory -Path $outputDirectory | Out-Null
    }
    [System.IO.File]::WriteAllText($OutputPath, $builder.ToString(), [System.Text.Encoding]::UTF8)
}

function Get-ScenarioDefinitions {
    $make = {
        param($id, $name, $model, $template, $start, $target, $dynamic, $bio, $initial, $shelf, $fixedWeather = $null)
        $runs = foreach ($fraction in @(0.05, 0.10, 0.20)) {
            $weather = if ($null -eq $fixedWeather) { 1.0 + $fraction } else { $fixedWeather }
            @{ Name="$id $([int]($fraction*100))%"; Model=$model; Template=$template; ConveyorStart=$start; ConveyorTarget=$target; WeatherabilityEnd=$weather; FshChange=$shelf; DynamicOcean=$dynamic; BioPump=$bio; ConveyorDegree=$fraction; InitialPco2=$initial }
        }
        [pscustomobject]@{ Id=$id; Name=$name; FinalTime=1000000.0; Runs=@($runs) }
    }
    @(
        (& $make '4A' 'Fig. 4A: static NPDW' 'NPDW' 'Step1_NPDW.inp' 2 2 0 0 1200 0)
        (& $make '4B' 'Fig. 4B: static NADW' 'NADW' 'Step1_NADW.inp' 1 1 0 0 500 0)
        (& $make '4C' 'Fig. 4C: feedback NPDW' 'NPDW' 'Step1_NPDW.inp' 2 2 1 1 1200 (-0.05))
        (& $make '4D' 'Fig. 4D: feedback NADW' 'NADW' 'Step1_NADW.inp' 1 1 1 1 500 (-0.05))
        (& $make '4E' 'Fig. 4E: SO to NPDW' 'NPDW' 'Step1_SO.inp' 3 2 1 1 1200 (-0.05) 1.05)
        (& $make '4F' 'Fig. 4F: SO to NADW' 'NADW' 'Step1_SO.inp' 3 1 1 1 500 (-0.05) 1.05)
    )
}

function Get-SupplementS7Definitions {
    $add = {
        param($id, $title, $model, $template, $start, $target, $dynamic, $bio, $shelf, $initial, $years, $weather = $null)
        return [pscustomobject]@{ Id=$id; Name=$title; Runs=@(foreach ($fraction in @(0.05,0.10,0.20)) {
            @{ Name="$id $([int]($fraction*100))%"; Model=$model; Template=$template; ConveyorStart=$start; ConveyorTarget=$target; WeatherabilityEnd=($(if ($null -eq $weather) { 1.0+$fraction } else { $weather })); FshChange=$shelf; DynamicOcean=$dynamic; BioPump=$bio; ConveyorDegree=$fraction; InitialPco2=$initial; FinalTime=$years }
        }) }
    }
    & $add 'S7A' 'S7 A: NPDW reduced shelf' 'NPDW' 'Step1_NPDW.inp' 2 2 0 0 (-0.05) 1200 1000000
    & $add 'S7B' 'S7 B: NADW reduced shelf' 'NADW' 'Step1_NADW.inp' 1 1 0 0 (-0.05) 500 1000000
    & $add 'S7C' 'S7 C: SO no shelf reduction' 'NPDW' 'Step1_SO.inp' 3 3 0 0 0 1200 1000000
    & $add 'S7D' 'S7 D: SO no shelf reduction' 'NADW' 'Step1_SO.inp' 3 3 0 0 0 500 1000000
    & $add 'S7E' 'S7 E: SO reduced shelf' 'NPDW' 'Step1_SO.inp' 3 3 0 0 (-0.05) 1200 1000000
    & $add 'S7F' 'S7 F: SO reduced shelf' 'NADW' 'Step1_SO.inp' 3 3 0 0 (-0.05) 500 1000000
    & $add 'S7G' 'S7 G: SO feedbacks' 'NPDW' 'Step1_SO.inp' 3 3 1 1 0 1200 1000000
    & $add 'S7H' 'S7 H: SO feedbacks' 'NADW' 'Step1_SO.inp' 3 3 1 1 0 500 1000000
    & $add 'S7I' 'S7 I: SO to NPDW, 2 Myr' 'NPDW' 'Step1_SO.inp' 3 2 1 1 0 1200 2000000 1.05
    & $add 'S7J' 'S7 J: SO to NADW, 2 Myr' 'NADW' 'Step1_SO.inp' 3 1 1 1 0 500 2000000 1.05
    & $add 'S7K' 'S7 K: SO to NPDW, 3 Myr' 'NPDW' 'Step1_SO.inp' 3 2 1 1 0 1200 3000000 1.05
    & $add 'S7L' 'S7 L: SO to NADW, 3 Myr' 'NADW' 'Step1_SO.inp' 3 1 1 1 0 500 3000000 1.05
}

function Get-SupplementS8Definitions {
    $add = {
        param($id, $title, $model, $template, $start, $target, $initial, $shelf)
        return [pscustomobject]@{ Id=$id; Name=$title; Runs=@(foreach ($fraction in @(0.05,0.10,0.20)) {
            @{ Name="$id Fsh $([int]($shelf*$fraction*100))%"; Model=$model; Template=$template; ConveyorStart=$start; ConveyorTarget=$target; WeatherabilityEnd=0.95; FshChange=$shelf*$fraction; DynamicOcean=1; BioPump=1; ConveyorDegree=$fraction; InitialPco2=$initial; FinalTime=1000000 }
        }) }
    }
    & $add 'S8A' 'S8 A: NPDW sea-level rise' 'NPDW' 'Step1_NPDW.inp' 2 2 800 1.0
    & $add 'S8B' 'S8 B: NPDW sea-level fall' 'NPDW' 'Step1_NPDW.inp' 2 2 800 (-1.0)
    & $add 'S8C' 'S8 C: SO rise, 800 ppm' 'NPDW' 'Step1_SO.inp' 3 3 800 1.0
    & $add 'S8D' 'S8 D: SO fall, 800 ppm' 'NPDW' 'Step1_SO.inp' 3 3 800 (-1.0)
    & $add 'S8E' 'S8 E: NADW sea-level rise' 'NADW' 'Step1_NADW.inp' 1 1 500 1.0
    & $add 'S8F' 'S8 F: NADW sea-level fall' 'NADW' 'Step1_NADW.inp' 1 1 500 (-1.0)
    & $add 'S8G' 'S8 G: SO rise, 500 ppm' 'NADW' 'Step1_SO.inp' 3 3 500 1.0
    & $add 'S8H' 'S8 H: SO fall, 500 ppm' 'NADW' 'Step1_SO.inp' 3 3 500 (-1.0)
}

function Invoke-SupplementSuite {
    param([ValidateSet('S7','S8','All')][string]$SetName = 'All', [switch]$SmokeTest)
    $definitions = @()
    if ($SetName -in @('S7','All')) { $definitions += @(Get-SupplementS7Definitions) }
    if ($SetName -in @('S8','All')) { $definitions += @(Get-SupplementS8Definitions) }
    $rootName = if ($SetName -eq 'S7') { 'FigureS7' } elseif ($SetName -eq 'S8') { 'FigureS8' } else { 'FigureS7_S8' }
    $root = Join-Path $PSScriptRoot ("results\$rootName")
    New-Item -ItemType Directory -Path $root -Force | Out-Null
    foreach ($scenario in $definitions) {
        $scenarioRoot = Join-Path $root $scenario.Id
        New-Item -ItemType Directory -Path $scenarioRoot -Force | Out-Null
        $completed = @()
        foreach ($spec in $scenario.Runs) {
            $folder = "Loscar_$($spec.Model)"
            if ($scenario.Id -like 'S8*') { $folder += '_FSH' }
            $modelDirectory = Join-Path $PSScriptRoot $folder
            $runDirectory = Join-Path $scenarioRoot ($spec.Name -replace '[^A-Za-z0-9_-]', '_')
            $result = Invoke-ReviewerModel -Name $spec.Model -ModelDirectory $modelDirectory -TemplateName $spec.Template -RunDirectory $runDirectory -WeatherabilityEnd $spec.WeatherabilityEnd -FshChange $spec.FshChange -DynamicOcean $spec.DynamicOcean -BioPump $spec.BioPump -ConveyorStart $spec.ConveyorStart -ConveyorTarget $spec.ConveyorTarget -ConveyorDegree $spec.ConveyorDegree -InitialPco2 $spec.InitialPco2 -FinalTime $spec.FinalTime -OutputCount 1000 -SmokeTest:$SmokeTest
            $result.Name = $spec.Name
            $completed += $result
        }
        New-LoscarSummarySvg -Runs $completed -Title $scenario.Name -OutputPath (Join-Path $scenarioRoot "$($scenario.Id)_summary.svg")
    }
    Write-Host "Supplement suite complete: $root" -ForegroundColor Green
    return $root
}

function Invoke-ScenarioSuite {
    $resultRoot = Join-Path $PSScriptRoot 'results\Figure4'
    New-Item -ItemType Directory -Path $resultRoot -Force | Out-Null
    $successfulRuns = @()
    foreach ($scenario in @(Get-ScenarioDefinitions)) {
        $scenarioDirectory = Join-Path $resultRoot $scenario.Id
        New-Item -ItemType Directory -Path $scenarioDirectory -Force | Out-Null
        $scenarioRuns = @()
        foreach ($spec in $scenario.Runs) {
            $folder = "Loscar_$($spec.Model)"
            if ($scenario.Id -like 'S8*') { $folder += '_FSH' }
            $modelDirectory = Join-Path $PSScriptRoot $folder
            $runDirectory = Join-Path $scenarioDirectory ($spec.Name -replace '[^A-Za-z0-9_-]', '_')
            Write-Host ("Running {0}: {1} ..." -f $scenario.Id, $spec.Name) -ForegroundColor Cyan
            $result = Invoke-ReviewerModel -Name $spec.Model -ModelDirectory $modelDirectory `
                -TemplateName $spec.Template -RunDirectory $runDirectory `
                -WeatherabilityEnd $spec.WeatherabilityEnd -FshChange $spec.FshChange `
                -DynamicOcean $spec.DynamicOcean -BioPump $spec.BioPump `
                -ConveyorStart $spec.ConveyorStart -ConveyorTarget $spec.ConveyorTarget `
                -ConveyorDegree $spec.ConveyorDegree -InitialPco2 $spec.InitialPco2 -FinalTime $scenario.FinalTime -OutputCount 1000
            $result.Name = $spec.Name
            $successfulRuns += $result
            $scenarioRuns += $result
        }
        New-LoscarSummarySvg -Runs $scenarioRuns -Title $scenario.Name -OutputPath (Join-Path $scenarioDirectory "$($scenario.Id)_summary.svg")
    }

    $summaryPath = Join-Path $resultRoot 'scenario_summary.svg'
    New-LoscarSummarySvg -Runs $successfulRuns -OutputPath $summaryPath
    $summaryLines = @('Scenario suite: six table scenarios', 'Final time: 1000000 years', 'Differences: final - initial', '')
    foreach ($run in $successfulRuns) {
        $pco2 = Read-NumericSeries (Join-Path $run.Directory 'pco2a.dat')
        $atlantic = Read-NumericSeries (Join-Path $run.Directory 'ccda.dat')
        $pacific = Read-NumericSeries (Join-Path $run.Directory 'ccdp.dat')
        $summaryLines += ("{0}: CO2 change={1}; Atlantic CCD change={2}; Pacific CCD change={3}" -f $run.Name, (Format-InvariantNumber ($pco2[$pco2.Count - 1] - $pco2[0])), (Format-InvariantNumber ($atlantic[$atlantic.Count - 1] - $atlantic[0])), (Format-InvariantNumber ($pacific[$pacific.Count - 1] - $pacific[0])))
    }
    [System.IO.File]::WriteAllLines((Join-Path $resultRoot 'scenario_summary.txt'), $summaryLines, [System.Text.Encoding]::UTF8)
    Write-Host "`nScenario suite complete: $resultRoot" -ForegroundColor Green
    Write-Host "Summary plot: $summaryPath" -ForegroundColor Green
    return $resultRoot
}

function Invoke-ReviewerWorkflow {
    $selectedCodeVersion = $CodeVersion
    $selectedModel = $Model
    $selectedInputMode = $InputMode
    $selectedWeatherability = $WeatherabilityEnd
    $selectedFshChange = $FshChange
    $selectedDynamicOcean = $DynamicOcean
    $selectedBioPump = $BioPump
    $selectedConveyorStart = $ConveyorStart
    $selectedConveyorTarget = $ConveyorTarget
    $selectedConveyorDegree = $ConveyorDegree

    if (-not $selectedModel) {
        Write-Host 'LOSCAR model runner' -ForegroundColor Cyan
        $modelChoice = Read-MenuChoice 'Model' @('NADW', 'NPDW', 'NADW + NPDW') 3
        $selectedModel = @('NADW', 'NPDW', 'Both')[$modelChoice - 1]

        $inputChoice = Read-MenuChoice 'Initial input' @('Circulation-specific Step1 input', 'Step1_SO input') 1
        $selectedInputMode = @('Circulation', 'SO')[$inputChoice - 1]

        $weatherChoice = Read-MenuChoice 'Weatherability endpoint (linear from 1.00)' @('0.80', '0.90', '0.95', '1.00', '1.05', '1.10', '1.20') 4
        $selectedWeatherability = @(0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2)[$weatherChoice - 1]

        $fshChoice = Read-MenuChoice 'FSHLF change from model baseline' @('0%', '-5%', '+5%', '-10%', '+10%', '-20%', '+20%') 1
        $selectedFshChange = @(0.0, -0.05, 0.05, -0.1, 0.1, -0.2, 0.2)[$fshChoice - 1]

        $dynamicChoice = Read-MenuChoice 'Dynamic ocean efficiency' @('On', 'Off') 1
        $selectedDynamicOcean = @(1, 0)[$dynamicChoice - 1]
        $bioChoice = Read-MenuChoice 'Temperature-dependent biological pump' @('On', 'Off') 1
        $selectedBioPump = @(1, 0)[$bioChoice - 1]

        $startChoice = Read-MenuChoice 'Conveyor start mode' @('NADW', 'NPDW', 'SO') 3
        $selectedConveyorStart = $startChoice
        $targetChoice = Read-MenuChoice 'Conveyor target mode' @('NADW', 'NPDW', 'SO') 1
        $selectedConveyorTarget = $targetChoice
        $degreeChoice = Read-MenuChoice 'Conveyor target-mode fraction' @('5%', '10%', '20%') 1
        $selectedConveyorDegree = @(0.05, 0.1, 0.2)[$degreeChoice - 1]
    }

    $suffix = if ($selectedCodeVersion -eq 'FSH') { '_FSH' } else { '' }
    $nadwDirectory = Join-Path $PSScriptRoot ("Loscar_NADW{0}" -f $suffix)
    $npdwDirectory = Join-Path $PSScriptRoot ("Loscar_NPDW{0}" -f $suffix)
    if (-not $nadwDirectory -or -not $npdwDirectory) {
        throw 'Could not locate both LOSCAR model directories beside the launcher.'
    }

    $modelsToRun = @()
    if ($selectedModel -eq 'NADW' -or $selectedModel -eq 'Both') { $modelsToRun += 'NADW' }
    if ($selectedModel -eq 'NPDW' -or $selectedModel -eq 'Both') { $modelsToRun += 'NPDW' }

    $conditionName = Get-ConditionFolderName -WeatherabilityEnd $selectedWeatherability -FshChange $selectedFshChange -ConveyorDegree $selectedConveyorDegree
    $resultRoot = Join-Path $PSScriptRoot "results\$conditionName"
    New-Item -ItemType Directory -Path $resultRoot -Force | Out-Null
    $successfulRuns = @()

    foreach ($modelName in $modelsToRun) {
        $modelDirectory = $nadwDirectory
        $templateName = 'Step1_NADW.inp'
        if ($modelName -eq 'NPDW') {
            $modelDirectory = $npdwDirectory
            $templateName = 'Step1_NPDW.inp'
        }
        if ($selectedInputMode -eq 'SO') {
            $templateName = 'Step1_SO.inp'
        }

        Write-Host "`nRunning $modelName ..." -ForegroundColor Cyan
        try {
            $successfulRuns += Invoke-ReviewerModel -Name $modelName -ModelDirectory $modelDirectory `
                -TemplateName $templateName -RunDirectory (Join-Path $resultRoot $modelName) `
                -WeatherabilityEnd $selectedWeatherability -FshChange $selectedFshChange `
                -DynamicOcean $selectedDynamicOcean -BioPump $selectedBioPump -ConveyorStart $selectedConveyorStart `
                -ConveyorTarget $selectedConveyorTarget -ConveyorDegree $selectedConveyorDegree `
                -SmokeTest:$SmokeTest
            Write-Host "$modelName completed." -ForegroundColor Green
        }
        catch {
            Write-Host $_.Exception.Message -ForegroundColor Red
        }
    }

    if ($successfulRuns.Count -eq 0) {
        throw "No model completed successfully. Results: $resultRoot"
    }

    $svgPath = Join-Path $resultRoot 'co2_ccd_difference_summary.svg'
    New-LoscarSummarySvg -Runs $successfulRuns -OutputPath $svgPath
    Write-Host "`nResults: $resultRoot" -ForegroundColor Green
    Write-Host "Plot:    $svgPath" -ForegroundColor Green
    return $resultRoot
}

if (-not (Get-Variable -Name ReviewerToolsLibraryMode -Scope Script -ErrorAction SilentlyContinue)) {
    try {
        if ($ScenarioSet -eq 'All') {
            Invoke-ScenarioSuite | Out-Null
        } elseif ($ScenarioSet -eq 'SupplementS7') {
            Invoke-SupplementSuite -SetName S7 | Out-Null
        } elseif ($ScenarioSet -eq 'SupplementS8') {
            Invoke-SupplementSuite -SetName S8 | Out-Null
        } else {
            Invoke-ReviewerWorkflow | Out-Null
        }
        exit 0
    }
    catch {
        Write-Host $_.Exception.Message -ForegroundColor Red
        exit 1
    }
}
