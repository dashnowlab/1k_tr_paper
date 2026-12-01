param([Parameter(Mandatory = $true)][string]$InputPptx)

$ErrorActionPreference = 'Stop'
$InputPptx = [System.IO.Path]::GetFullPath($InputPptx)
$ppt = New-Object -ComObject PowerPoint.Application
$ppt.Visible = -1
$presentation = $null
try {
    $presentation = $ppt.Presentations.Open($InputPptx, $true, $true, $false)
    $slides = @()
    foreach ($slide in $presentation.Slides) {
        $title = ''
        foreach ($shape in $slide.Shapes) {
            try {
                if ($shape.HasTextFrame -and $shape.TextFrame.HasText) {
                    $candidate = $shape.TextFrame.TextRange.Text.Trim()
                    if ($candidate -and ($shape.Top -lt 100) -and ($shape.Width -gt 300)) {
                        $title = $candidate
                        break
                    }
                }
            } catch {}
        }
        $notes = ''
        try { $notes = $slide.NotesPage.Shapes.Placeholders.Item(2).TextFrame.TextRange.Text.Trim() } catch {}
        $slides += [ordered]@{
            Index = $slide.SlideIndex
            Title = $title
            ShapeCount = $slide.Shapes.Count
            NotesCharacters = $notes.Length
        }
    }
    [ordered]@{
        Path = $InputPptx
        FileBytes = (Get-Item -LiteralPath $InputPptx).Length
        SlideCount = $presentation.Slides.Count
        SlideWidth = $presentation.PageSetup.SlideWidth
        SlideHeight = $presentation.PageSetup.SlideHeight
        SlidesWithoutNotes = @($slides | Where-Object { $_.NotesCharacters -eq 0 } | ForEach-Object { $_.Index })
        SlidesWithoutTitles = @($slides | Where-Object { -not $_.Title } | ForEach-Object { $_.Index })
        Slides = $slides
    } | ConvertTo-Json -Depth 6
}
finally {
    if ($presentation) {
        $presentation.Close()
        [System.Runtime.InteropServices.Marshal]::ReleaseComObject($presentation) | Out-Null
    }
    $ppt.Quit()
    [System.Runtime.InteropServices.Marshal]::ReleaseComObject($ppt) | Out-Null
}
