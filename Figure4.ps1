[CmdletBinding()]
param([switch]$SmokeTest)
$script:ReviewerToolsLibraryMode = $true
. (Join-Path $PSScriptRoot 'loscar_tools.ps1')
Invoke-ScenarioSuite | Out-Null
