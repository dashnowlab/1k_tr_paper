param(
    [Parameter(Mandatory = $true)][string]$InputPptx,
    [Parameter(Mandatory = $true)][string]$OutputDir
)

$ErrorActionPreference = 'Stop'
New-Item -ItemType Directory -Force -Path $OutputDir | Out-Null
$OutputDir = (Resolve-Path -LiteralPath $OutputDir).Path

$ppt = New-Object -ComObject PowerPoint.Application
$ppt.Visible = -1
$presentation = $ppt.Presentations.Open($InputPptx, $true, $true, $false)

$summary = [ordered]@{
    Width = $presentation.PageSetup.SlideWidth
    Height = $presentation.PageSetup.SlideHeight
    Slides = @()
}

foreach ($slide in $presentation.Slides) {
    $slideInfo = [ordered]@{
        Index = $slide.SlideIndex
        Name = $slide.Name
        Layout = [int]$slide.Layout
        Shapes = @()
    }
    foreach ($shape in $slide.Shapes) {
        $text = ''
        try {
            if ($shape.HasTextFrame -and $shape.TextFrame.HasText) {
                $text = $shape.TextFrame.TextRange.Text
            }
        } catch {}
        $fontName = ''
        $fontSize = 0
        $fontColor = 0
        try {
            if ($text) {
                $fontName = $shape.TextFrame.TextRange.Font.Name
                $fontSize = $shape.TextFrame.TextRange.Font.Size
                $fontColor = $shape.TextFrame.TextRange.Font.Color.RGB
            }
        } catch {}
        $slideInfo.Shapes += [ordered]@{
            Name = $shape.Name
            Type = [int]$shape.Type
            Left = [math]::Round($shape.Left, 2)
            Top = [math]::Round($shape.Top, 2)
            Width = [math]::Round($shape.Width, 2)
            Height = [math]::Round($shape.Height, 2)
            Text = $text
            FontName = $fontName
            FontSize = $fontSize
            FontColor = $fontColor
        }
    }
    $summary.Slides += $slideInfo
    $png = Join-Path $OutputDir ("slide-{0:D2}.png" -f $slide.SlideIndex)
    $slide.Export($png, 'PNG', 1600, 900)
}

$summary | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $OutputDir 'deck-inspection.json') -Encoding UTF8
$presentation.Close()
$ppt.Quit()
[System.Runtime.InteropServices.Marshal]::ReleaseComObject($presentation) | Out-Null
[System.Runtime.InteropServices.Marshal]::ReleaseComObject($ppt) | Out-Null
