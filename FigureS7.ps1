[CmdletBinding()]
param([switch]$SmokeTest)
$script:ReviewerToolsLibraryMode = $true
. (Join-Path $PSScriptRoot 'loscar_tools.ps1')
Invoke-SupplementSuite -SetName S7 -SmokeTest:$SmokeTest | Out-Null
