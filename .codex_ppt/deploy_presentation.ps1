param(
    [Parameter(Mandatory = $true)][string]$InputPptx,
    [Parameter(Mandatory = $true)][string]$TargetPptx,
    [Parameter(Mandatory = $true)][string]$BackupPptx,
    [int]$ExpectedSlides = 12
)

$ErrorActionPreference = 'Stop'
$InputPptx = [System.IO.Path]::GetFullPath($InputPptx)
$TargetPptx = [System.IO.Path]::GetFullPath($TargetPptx)
$BackupPptx = [System.IO.Path]::GetFullPath($BackupPptx)

if (-not (Test-Path -LiteralPath $InputPptx -PathType Leaf)) { throw "Input PPTX not found: $InputPptx" }
if (-not (Test-Path -LiteralPath $TargetPptx -PathType Leaf)) { throw "Target PPTX not found: $TargetPptx" }
if ([System.IO.Path]::GetExtension($TargetPptx) -ne '.pptx') { throw "Target must be a .pptx file" }

Add-Type -AssemblyName System.IO.Compression.FileSystem
$zip = [System.IO.Compression.ZipFile]::OpenRead($InputPptx)
try {
    $names = @($zip.Entries | ForEach-Object { $_.FullName })
    if ($names -notcontains '[Content_Types].xml') { throw 'PPTX package lacks [Content_Types].xml' }
    if ($names -notcontains 'ppt/presentation.xml') { throw 'PPTX package lacks ppt/presentation.xml' }
    $slideParts = @($names | Where-Object { $_ -match '^ppt/slides/slide\d+\.xml$' })
    if ($slideParts.Count -ne $ExpectedSlides) { throw "Expected $ExpectedSlides slide parts, found $($slideParts.Count)" }
}
finally {
    $zip.Dispose()
}

New-Item -ItemType Directory -Force -Path (Split-Path -Parent $BackupPptx) | Out-Null
Copy-Item -LiteralPath $TargetPptx -Destination $BackupPptx -Force
Copy-Item -LiteralPath $InputPptx -Destination $TargetPptx -Force

$inputHash = (Get-FileHash -LiteralPath $InputPptx -Algorithm SHA256).Hash
$targetHash = (Get-FileHash -LiteralPath $TargetPptx -Algorithm SHA256).Hash
if ($inputHash -ne $targetHash) { throw 'Copied target hash does not match the validated input' }

[ordered]@{
    Target = $TargetPptx
    Backup = $BackupPptx
    Bytes = (Get-Item -LiteralPath $TargetPptx).Length
    SHA256 = $targetHash
} | ConvertTo-Json
