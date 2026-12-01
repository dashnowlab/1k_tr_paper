param(
    [Parameter(Mandatory = $true)][string]$SourcePptx,
    [Parameter(Mandatory = $true)][string]$DraftPptx,
    [Parameter(Mandatory = $true)][string]$PreviewDir
)

$ErrorActionPreference = 'Stop'

function Rgb([int]$r, [int]$g, [int]$b) { return $r + 256 * $g + 65536 * $b }

$BLACK = Rgb 0 0 0
$WHITE = Rgb 255 255 255
$GOLD = Rgb 207 184 124
$DARKGOLD = Rgb 145 118 58
$LIGHTGOLD = Rgb 246 240 224
$LIGHTGRAY = Rgb 242 242 242
$MIDGRAY = Rgb 105 105 105
$DARKGRAY = Rgb 55 55 55
$PALEGREEN = Rgb 232 242 235
$GREEN = Rgb 54 105 72
$PALEBLUE = Rgb 232 240 247
$BLUE = Rgb 45 86 123
$PALEORANGE = Rgb 250 238 222
$ORANGE = Rgb 157 92 34

function Add-TextBox {
    param($Slide, [double]$Left, [double]$Top, [double]$Width, [double]$Height,
          [string]$Text, [double]$Size = 18, [int]$Color = 0,
          [bool]$Bold = $false, [int]$Align = 1, [string]$Name = '')
    $shape = $Slide.Shapes.AddTextBox(1, $Left, $Top, $Width, $Height)
    if ($Name) { $shape.Name = $Name }
    $shape.TextFrame.MarginLeft = 0
    $shape.TextFrame.MarginRight = 0
    $shape.TextFrame.MarginTop = 0
    $shape.TextFrame.MarginBottom = 0
    $shape.TextFrame.WordWrap = -1
    $shape.TextFrame.AutoSize = 0
    $shape.TextFrame.TextRange.Text = $Text
    $shape.TextFrame.TextRange.Font.Name = 'Arial'
    $shape.TextFrame.TextRange.Font.Size = $Size
    $shape.TextFrame.TextRange.Font.Bold = $(if ($Bold) { -1 } else { 0 })
    $shape.TextFrame.TextRange.Font.Color.RGB = $Color
    $shape.TextFrame.TextRange.ParagraphFormat.Alignment = $Align
    return $shape
}

function Add-Box {
    param($Slide, [double]$Left, [double]$Top, [double]$Width, [double]$Height,
          [int]$Fill, [int]$Line, [bool]$Rounded = $true, [string]$Name = '')
    $geometry = if ($Rounded) { 5 } else { 1 }
    $shape = $Slide.Shapes.AddShape($geometry, $Left, $Top, $Width, $Height)
    if ($Name) { $shape.Name = $Name }
    $shape.Fill.ForeColor.RGB = $Fill
    $shape.Fill.Solid()
    $shape.Line.ForeColor.RGB = $Line
    $shape.Line.Weight = 1
    return $shape
}

function Set-Notes {
    param($Slide, [string]$Text)
    $body = $Slide.NotesPage.Shapes.Placeholders.Item(2)
    $body.TextFrame.TextRange.Text = $Text
    $body.TextFrame.TextRange.Font.Name = 'Arial'
    $body.TextFrame.TextRange.Font.Size = 12
}

function Add-TaskRow {
    param($Slide, [double]$Top, [string]$Number, [string]$Title, [string]$Body, [int]$Fill, [int]$Accent)
    Add-Box $Slide 85 $Top 790 112 $Fill $Accent $true | Out-Null
    $circle = $Slide.Shapes.AddShape(9, 108, ($Top + 27), 58, 58)
    $circle.Fill.ForeColor.RGB = $Accent
    $circle.Fill.Solid()
    $circle.Line.Visible = 0
    $circle.TextFrame.TextRange.Text = $Number
    $circle.TextFrame.TextRange.Font.Name = 'Arial'
    $circle.TextFrame.TextRange.Font.Size = 22
    $circle.TextFrame.TextRange.Font.Bold = -1
    $circle.TextFrame.TextRange.Font.Color.RGB = $WHITE
    $circle.TextFrame.TextRange.ParagraphFormat.Alignment = 2
    $circle.TextFrame.VerticalAnchor = 3
    Add-TextBox $Slide 195 ($Top + 20) 645 28 $Title 20 $BLACK $true | Out-Null
    Add-TextBox $Slide 195 ($Top + 55) 645 44 $Body 14 $DARKGRAY $false | Out-Null
}

$DraftPptx = [System.IO.Path]::GetFullPath($DraftPptx)
$PreviewDir = [System.IO.Path]::GetFullPath($PreviewDir)
New-Item -ItemType Directory -Force -Path (Split-Path -Parent $DraftPptx) | Out-Null
New-Item -ItemType Directory -Force -Path $PreviewDir | Out-Null

$ppt = New-Object -ComObject PowerPoint.Application
$ppt.Visible = -1
$presentation = $null
try {
    $presentation = $ppt.Presentations.Open($SourcePptx, $false, $false, $false)
    $presentation.SaveAs($DraftPptx)

    # Slide 5: replace the formula-only panel with definitions and formulas.
    $slide5 = $presentation.Slides.Item(5)
    foreach ($name in @('Rounded Rectangle 40', 'TextBox 41', 'TextBox 42', 'TextBox 43')) {
        try { $slide5.Shapes.Item($name).Delete() } catch {}
    }
    Add-Box $slide5 455 347 440 105 $WHITE (Rgb 205 205 205) $true 'Diversity definitions panel' | Out-Null
    $rowTops = @(354, 386, 418)
    $labels = @('Heterozygosity', 'Entropy', 'Effective allele count')
    $definitions = @(
        'Chance that two randomly selected alleles have different lengths',
        'Higher when allele lengths are numerous and evenly distributed',
        'Equivalent number of equally common allele lengths'
    )
    $formulas = @('1 - sum(p_i^2)', '-sum(p_i log2 p_i)', '1 / sum(p_i^2)')
    for ($i = 0; $i -lt 3; $i++) {
        if ($i -gt 0) {
            $line = $slide5.Shapes.AddLine(468, ($rowTops[$i] - 5), 882, ($rowTops[$i] - 5))
            $line.Line.ForeColor.RGB = Rgb 220 220 220
            $line.Line.Weight = 0.75
        }
        Add-TextBox $slide5 468 $rowTops[$i] 120 24 $labels[$i] 11.5 $(if ($i -eq 2) { $DARKGOLD } else { $BLACK }) $true | Out-Null
        Add-TextBox $slide5 590 $rowTops[$i] 205 26 $definitions[$i] 9.6 $DARKGRAY $false | Out-Null
        Add-TextBox $slide5 798 $rowTops[$i] 84 24 $formulas[$i] 9.3 $(if ($i -eq 2) { $DARKGOLD } else { $BLUE }) $true 2 | Out-Null
    }
    Set-Notes $slide5 @"
These three measures summarize allele-length diversity from different perspectives. Heterozygosity is the probability that two randomly selected alleles have different lengths. Entropy increases when a locus has more allele lengths and those lengths have more even frequencies. Effective allele count translates the observed frequency distribution into the number of equally common allele lengths that would produce the same diversity. A value near one indicates that one allele length dominates; larger values indicate broader diversity.

Source: src/downstream/cn_lps_stats_atarva.py, _distribution_summary; src/downstream/cn_lps_stats_atarva.md
"@

    # Add slide 13 from the established content template.
    $presentation.Slides.Item(12).Duplicate() | Out-Null
    $slide13 = $presentation.Slides.Item(13)
    $keep = @('Rectangle 11', 'Straight Connector 3', 'Rectangle 1', 'TextBox 2', 'Picture 5', 'TextBox 6')
    for ($i = $slide13.Shapes.Count; $i -ge 1; $i--) {
        $shape = $slide13.Shapes.Item($i)
        if ($keep -notcontains $shape.Name) { $shape.Delete() }
    }
    $slide13.Shapes.Item('TextBox 2').TextFrame.TextRange.Text = 'Statistics to do: total allele length'
    $slide13.Shapes.Item('TextBox 6').TextFrame.TextRange.Text = '13'

    Add-TextBox $slide13 75 112 810 46 'Add total allele length as a third population measurement alongside CN and LPS.' 21 $BLACK $true 2 | Out-Null
    Add-TaskRow $slide13 180 '1' 'Define total allele length' 'Measure the full called allele, including interruptions and non-target sequence. Confirm whether results will use base pairs or motif-normalized repeat units.' $LIGHTGOLD $DARKGOLD
    Add-TaskRow $slide13 310 '2' 'Calculate variability and the full statistics set' 'Generate distribution, diversity and rare-allele summaries from total allele length, using the same denominator and missingness rules documented for CN and LPS.' $PALEBLUE $BLUE

    Add-Box $slide13 85 445 790 40 $BLACK $BLACK $true | Out-Null
    Add-TextBox $slide13 100 456 760 20 'Deliverable: one new, clearly prefixed output group for total allele length statistics' 15 $WHITE $true 2 | Out-Null
    Set-Notes $slide13 @"
The next statistics task is to add total allele length as a third measurement beside CN and LPS. First, we need a precise definition: the complete called allele should include interruptions and other sequence represented within the allele, and we need to choose whether to report base pairs or motif-normalized units. Second, we will apply the same population summaries used for CN and LPS. This includes measures of center and spread, diversity measures, allele histograms, and rare or singleton observations. The new fields should use a distinct prefix and should preserve the same denominator and missingness conventions.

Source: project statistics to-do requested for this research update; existing comparison framework in src/downstream/cn_lps_stats_atarva.py
"@

    $presentation.Save()
    foreach ($slideIndex in @(5, 13)) {
        $png = Join-Path $PreviewDir ("slide-{0:D2}.png" -f $slideIndex)
        $presentation.Slides.Item($slideIndex).Export($png, 'PNG', 1600, 900)
    }
}
finally {
    if ($presentation) {
        $presentation.Close()
        [System.Runtime.InteropServices.Marshal]::ReleaseComObject($presentation) | Out-Null
    }
    $ppt.Quit()
    [System.Runtime.InteropServices.Marshal]::ReleaseComObject($ppt) | Out-Null
}
