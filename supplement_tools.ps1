[CmdletBinding()]
param(
    [ValidateSet('S7', 'S8', 'All')]
    [string]$Figure = 'All',
    [switch]$SmokeTest
)

$ErrorActionPreference = 'Stop'
$script:ReviewerToolsLibraryMode = $true
. (Join-Path $PSScriptRoot 'loscar_tools.ps1')

Invoke-SupplementSuite -SetName $Figure -SmokeTest:$SmokeTest | Out-Null
