param(
    [Parameter(Mandatory = $true)][string]$SourcePptx,
    [Parameter(Mandatory = $true)][string]$DraftPptx,
    [Parameter(Mandatory = $true)][string]$PreviewDir,
    [Parameter(Mandatory = $true)][string]$LogoPath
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
          [int]$Fill, [int]$Line = 0, [double]$Radius = 5, [string]$Name = '')
    $geometry = if ($Radius -gt 0) { 5 } else { 1 }
    $shape = $Slide.Shapes.AddShape($geometry, $Left, $Top, $Width, $Height)
    if ($Name) { $shape.Name = $Name }
    $shape.Fill.ForeColor.RGB = $Fill
    $shape.Fill.Solid()
    $shape.Line.ForeColor.RGB = $Line
    $shape.Line.Weight = 1
    return $shape
}

function Add-LabelBox {
    param($Slide, [double]$Left, [double]$Top, [double]$Width, [double]$Height,
          [string]$Title, [string]$Body, [int]$Fill = 0, [int]$Accent = 0,
          [double]$TitleSize = 18, [double]$BodySize = 14)
    Add-Box $Slide $Left $Top $Width $Height $Fill $Accent 5 | Out-Null
    Add-TextBox $Slide ($Left + 14) ($Top + 12) ($Width - 28) 24 $Title $TitleSize $Accent $true | Out-Null
    Add-TextBox $Slide ($Left + 14) ($Top + 43) ($Width - 28) ($Height - 52) $Body $BodySize $DARKGRAY $false | Out-Null
}

function Add-SectionLabel {
    param($Slide, [double]$Left, [double]$Top, [double]$Width, [string]$Text, [int]$Fill = 0)
    $s = Add-Box $Slide $Left $Top $Width 25 $Fill $Fill 0
    $s.TextFrame.TextRange.Text = $Text
    $s.TextFrame.MarginLeft = 8
    $s.TextFrame.MarginTop = 3
    $s.TextFrame.TextRange.Font.Name = 'Arial'
    $s.TextFrame.TextRange.Font.Size = 12
    $s.TextFrame.TextRange.Font.Bold = -1
    $s.TextFrame.TextRange.Font.Color.RGB = $WHITE
    return $s
}

function Add-ArrowLine {
    param($Slide, [double]$X1, [double]$Y1, [double]$X2, [double]$Y2, [int]$Color = 0)
    $line = $Slide.Shapes.AddLine($X1, $Y1, $X2, $Y2)
    $line.Line.ForeColor.RGB = $Color
    $line.Line.Weight = 2
    $line.Line.EndArrowheadStyle = 3
    return $line
}

function Set-TitleAndPage {
    param($Slide, [string]$Title, [int]$Page)
    foreach ($shape in $Slide.Shapes) {
        if ($shape.Name -eq 'Rectangle 1') {
            $shape.Visible = -1
            $shape.Fill.Visible = -1
            $shape.Fill.Transparency = 0
            $shape.Fill.ForeColor.RGB = $GOLD
            $shape.Line.Visible = 0
        }
        if ($shape.Name -eq 'Straight Connector 3') {
            $shape.Visible = -1
            $shape.Line.Visible = -1
            $shape.Line.ForeColor.RGB = $GOLD
            $shape.Line.Weight = 1.5
        }
        if ($shape.Name -eq 'Picture 5') {
            $shape.Visible = -1
        }
        if ($shape.Name -eq 'Rectangle 11') {
            $shape.Visible = -1
            $shape.Fill.Visible = -1
            $shape.Fill.Transparency = 0
            $shape.Fill.ForeColor.RGB = $BLACK
            $shape.Line.Visible = 0
        }
        if ($shape.Name -eq 'TextBox 2') {
            $shape.Visible = -1
            $shape.TextFrame.TextRange.Text = $Title
            $shape.TextFrame.TextRange.Font.Name = 'Arial'
            $shape.TextFrame.TextRange.Font.Size = 27
            $shape.TextFrame.TextRange.Font.Bold = -1
            $shape.TextFrame.TextRange.Font.Color.RGB = $BLACK
        }
        if ($shape.Name -eq 'TextBox 6') {
            $shape.Visible = -1
            $shape.TextFrame.TextRange.Text = [string]$Page
        }
    }
}

function Rebuild-Chrome {
    param($Slide, [string]$LogoPath, [int]$Page)
    $removeNames = @('Rectangle 1', 'Straight Connector 3', 'Picture 5', 'TextBox 6', 'Rectangle 11')
    for ($i = $Slide.Shapes.Count; $i -ge 1; $i--) {
        $shape = $Slide.Shapes.Item($i)
        if ($removeNames -contains $shape.Name) { $shape.Delete() }
    }
    $rail = Add-Box $Slide 0 0 16 540 $GOLD $GOLD 0 'Rectangle 1'
    $rail.Line.Visible = 0
    $line = $Slide.Shapes.AddLine(50, 84, 910, 84)
    $line.Name = 'Straight Connector 3'
    $line.Line.ForeColor.RGB = $GOLD
    $line.Line.Weight = 1.5
    $logo = $Slide.Shapes.AddPicture($LogoPath, 0, -1, 754, 28, 156, 35)
    $logo.Name = 'Picture 5'
    $footer = Add-Box $Slide 50 505 860 24 $BLACK $BLACK 0 'Rectangle 11'
    $footer.Line.Visible = 0
    $pageBox = Add-TextBox $Slide 876 510 32 11 ([string]$Page) 9 (Rgb 112 112 112) $false 2 'TextBox 6'
    $rail.ZOrder(1)
    $line.ZOrder(1)
    $logo.ZOrder(0)
    $footer.ZOrder(1)
    $pageBox.ZOrder(0)
}

function Set-Notes {
    param($Slide, [string]$Narration)
    try {
        $body = $Slide.NotesPage.Shapes.Placeholders.Item(2)
        $body.TextFrame.TextRange.Text = $Narration
        $body.TextFrame.TextRange.Font.Name = 'Arial'
        $body.TextFrame.TextRange.Font.Size = 12
    } catch {
        Write-Warning "Could not add notes to slide $($Slide.SlideIndex): $($_.Exception.Message)"
    }
}

function Add-FieldList {
    param($Slide, [double]$Left, [double]$Top, [double]$Width, [double]$Height,
          [string]$Heading, [string[]]$Fields, [int]$Accent, [double]$FontSize = 11.5)
    Add-Box $Slide $Left $Top $Width $Height $WHITE (Rgb 210 210 210) 5 | Out-Null
    Add-SectionLabel $Slide $Left $Top $Width $Heading $Accent | Out-Null
    $text = $Fields -join "`r`n"
    $tb = Add-TextBox $Slide ($Left + 10) ($Top + 34) ($Width - 20) ($Height - 42) $text $FontSize $DARKGRAY $false
    $tb.TextFrame.TextRange.ParagraphFormat.SpaceAfter = 0
    $tb.TextFrame.TextRange.ParagraphFormat.SpaceWithin = 0.9
}

$draftDir = Split-Path -Parent $DraftPptx
New-Item -ItemType Directory -Force -Path $draftDir | Out-Null
New-Item -ItemType Directory -Force -Path $PreviewDir | Out-Null
$DraftPptx = [System.IO.Path]::GetFullPath($DraftPptx)
$PreviewDir = [System.IO.Path]::GetFullPath($PreviewDir)
$LogoPath = [System.IO.Path]::GetFullPath($LogoPath)

$ppt = New-Object -ComObject PowerPoint.Application
$ppt.Visible = -1
$presentation = $null
try {
    $presentation = $ppt.Presentations.Open($SourcePptx, $false, $false, $false)
    $presentation.SaveAs($DraftPptx)

    # Create ten new content slides from the untouched visual template on slide 2.
    1..10 | ForEach-Object { $presentation.Slides.Item(2).Duplicate() | Out-Null }
    for ($i = 2; $i -le 12; $i++) {
        Rebuild-Chrome $presentation.Slides.Item($i) $LogoPath $i
    }

    Set-Notes $presentation.Slides.Item(1) @"
Today I will describe the cn_lps_stats_atarva.py workflow. The goal of the script is to turn a merged ATaRVa VCF into one extended per-locus table that contains copy-number statistics, DS-derived longest pure segment statistics, paired comparisons and quality-control measures. I will focus on what the script calculates, how each output group is defined and which ideas were adapted from TRTools and TRExplorer.

Sources: src/downstream/cn_lps_stats_atarva.py; src/downstream/cn_lps_stats_atarva.md
"@

    # Slide 2: roadmap
    $s = $presentation.Slides.Item(2)
    Set-TitleAndPage $s 'Analysis roadmap' 2
    $roadTitles = @('Input', 'Parse', 'Summarize', 'Compare', 'QC')
    $roadBodies = @(
        "Merged ATaRVa VCF`r`nGT, CN, DS, DP, SD",
        "One locus at a time`r`nAllele-aware alignment",
        "CN and LPS`r`nPopulation distributions",
        "Reference CN`r`nCN versus LPS",
        "Calls, HWE, depth`r`nAllele balance"
    )
    for ($i = 0; $i -lt 5; $i++) {
        $x = 66 + $i * 170
        Add-Box $s $x 185 140 140 $(if ($i % 2 -eq 0) { $LIGHTGOLD } else { $LIGHTGRAY }) $GOLD 5 | Out-Null
        Add-TextBox $s ($x + 12) 203 116 24 ([string]($i + 1)) 20 $DARKGOLD $true 2 | Out-Null
        Add-TextBox $s ($x + 10) 238 120 24 $roadTitles[$i] 17 $BLACK $true 2 | Out-Null
        Add-TextBox $s ($x + 10) 274 120 42 $roadBodies[$i] 12.5 $DARKGRAY $false 2 | Out-Null
        if ($i -lt 4) { Add-ArrowLine $s ($x + 143) 255 ($x + 166) 255 $DARKGOLD | Out-Null }
    }
    Add-TextBox $s 65 375 820 56 'One pass through the VCF produces one extended, analysis-ready row per tandem-repeat locus.' 21 $BLACK $true 2 | Out-Null
    Set-Notes $s @"
This slide gives the structure of the script. The input is one merged ATaRVa VCF. For each locus, the script parses five sample-level fields, reconstructs the measurements that are available, calculates population summaries, compares copy number with the reference and with LPS, and then adds quality-control measures. The important implementation detail is that the VCF is read once, so all output groups are generated together for the same locus.

Source: src/downstream/cn_lps_stats_atarva.py; src/downstream/cn_lps_stats_atarva.md
"@

    # Slide 3: purpose and inputs
    $s = $presentation.Slides.Item(3)
    Set-TitleAndPage $s 'Purpose and required VCF fields' 3
    Add-TextBox $s 62 112 410 58 'The script converts a multisample ATaRVa VCF into one extended statistics row per locus.' 22 $BLACK $true | Out-Null
    Add-TextBox $s 62 188 395 122 "It keeps CN and LPS as separate allele measurements, reports their denominators explicitly, and attaches genotype and sequencing QC to the same row." 17 $DARKGRAY | Out-Null
    Add-LabelBox $s 495 112 190 74 'GT' 'Called alleles, ploidy and genotype status' $LIGHTGOLD $DARKGOLD 18 12.5
    Add-LabelBox $s 705 112 190 74 'CN' 'Total repeat copy number for each allele' $PALEBLUE $BLUE 18 12.5
    Add-LabelBox $s 495 204 190 74 'DS' 'Motif decomposition used to reconstruct LPS' $PALEGREEN $GREEN 18 12.5
    Add-LabelBox $s 705 204 190 74 'DP' 'Sequencing depth measured for each sample' $LIGHTGRAY $MIDGRAY 18 12.5
    Add-LabelBox $s 600 296 190 74 'SD' 'Allele-support values used for balance' $PALEORANGE $ORANGE 18 12.5
    Add-TextBox $s 62 350 430 66 'Locus metadata comes from MOTIF, START, END, REFCN and ID in the VCF record.' 16 $DARKGOLD $true | Out-Null
    Add-Box $s 62 430 833 38 $BLACK $BLACK 0 | Out-Null
    Add-TextBox $s 78 439 800 20 'Output: 99 tab-delimited fields for every retained locus' 18 $WHITE $true 2 | Out-Null
    Set-Notes $s @"
The input must contain GT, CN, DS, DP and SD. GT tells us whether an allele is called and whether the genotype is haploid or diploid. CN is ATaRVa's total copy-number estimate. DS describes the motif decomposition and is the source for LPS. DP and SD support quality-control summaries. Locus coordinates, motif and reference copy number come from the record-level fields. The script does not infer missing measurements silently. It records the missing counts and therefore allows the CN and LPS denominators to differ.

Source: src/downstream/cn_lps_stats_atarva.py, especially _sample_values and _parse_locus; src/downstream/cn_lps_stats_atarva.md
"@

    # Slide 4: processing workflow
    $s = $presentation.Slides.Item(4)
    Set-TitleAndPage $s 'One-pass per-locus processing' 4
    $steps = @(
        @('1  Read record', 'Validate VCF width and recover locus metadata.'),
        @('2  Select samples', 'Use all samples or an exact sample-name list.'),
        @('3  Align alleles', 'Match GT, CN and DS values without inventing calls.'),
        @('4  Build measurements', 'Collect CN, LPS, paired values, depth and balance.'),
        @('5  Write one row', 'Append distributions, comparisons and QC fields.')
    )
    for ($i = 0; $i -lt $steps.Count; $i++) {
        $y = 115 + $i * 72
        Add-Box $s 76 $y 800 56 $(if ($i % 2 -eq 0) { $LIGHTGOLD } else { $WHITE }) $GOLD 5 | Out-Null
        Add-TextBox $s 94 ($y + 12) 190 25 $steps[$i][0] 18 $BLACK $true | Out-Null
        Add-TextBox $s 300 ($y + 13) 550 27 $steps[$i][1] 15 $DARKGRAY | Out-Null
        if ($i -lt 4) { Add-ArrowLine $s 476 ($y + 57) 476 ($y + 70) $DARKGOLD | Out-Null }
    }
    Add-TextBox $s 76 474 800 20 'Progress is flushed every 1,000 records; malformed records stop the run with a line-specific error.' 13 $MIDGRAY $false 2 | Out-Null
    Set-Notes $s @"
The script streams through the file instead of loading the whole VCF into memory. At each record it validates the number of columns, reads the locus metadata and selects the requested samples. The allele lists require careful alignment because an ATaRVa homozygous call can contain two genotype alleles but only one DS value. The script duplicates that single value only when the genotype proves that both alleles are identical. Other mismatches remain missing. Once the allele-level measurements are assembled, all statistics are written in one row.

Source: src/downstream/cn_lps_stats_atarva.py; shared parsing helpers in src/downstream/lpsSTR_atarva.py
"@

    # Slide 5: CN distributions
    $s = $presentation.Slides.Item(5)
    Set-TitleAndPage $s 'Copy-number distribution statistics' 5
    Add-TextBox $s 65 110 360 48 'CN is the total number of repeat units reported by ATaRVa for each observed allele.' 19 $BLACK $true | Out-Null
    $bars = @(70, 130, 225, 175, 105, 55)
    for ($i = 0; $i -lt $bars.Count; $i++) {
        $h = $bars[$i] * 0.65
        $bar = Add-Box $s (76 + $i * 48) (360 - $h) 30 $h $(if ($i -eq 2) { $GOLD } else { Rgb 190 190 190 }) $WHITE 0
        Add-TextBox $s (72 + $i * 48) 370 40 18 ([string](8 + $i * 2)) 11 $MIDGRAY $false 2 | Out-Null
    }
    $axis = $s.Shapes.AddLine(68, 360, 365, 360); $axis.Line.ForeColor.RGB = $BLACK
    Add-TextBox $s 145 398 170 20 'Copy number' 13 $MIDGRAY $true 2 | Out-Null
    Add-LabelBox $s 455 110 200 104 'Location and spread' "min, median, mean, P99, max`r`nrange, variance, stdev, CV, IQR" $LIGHTGOLD $DARKGOLD 15 11.5
    Add-LabelBox $s 675 110 220 104 'Allele composition' "mode, unique lengths, histogram`r`nmajor allele frequency" $PALEBLUE $BLUE 16 13
    Add-LabelBox $s 455 234 200 104 'Diversity' "heterozygosity, entropy`r`neffective allele count" $PALEGREEN $GREEN 16 13
    Add-LabelBox $s 675 234 220 104 'Rare variation' "singleton categories`r`nrare allele count and fraction" $PALEORANGE $ORANGE 16 13
    Add-Box $s 455 352 440 92 $BLACK $BLACK 5 | Out-Null
    Add-TextBox $s 475 364 400 18 'Heterozygosity = 1 - sum(p_i^2)' 15 $WHITE $true 2 | Out-Null
    Add-TextBox $s 475 389 400 18 'Entropy = -sum(p_i log2 p_i)' 15 $WHITE $true 2 | Out-Null
    Add-TextBox $s 475 408 400 18 'Effective alleles = 1 / sum(p_i^2)' 13 $GOLD $true 2 | Out-Null
    Set-Notes $s @"
CN statistics use observed alleles rather than samples as the denominator. The basic summaries describe the center, upper tail and spread of the allele distribution. The population standard deviation uses division by N, and the coefficient of variation divides that standard deviation by the mean. The script also describes population diversity. Heterozygosity increases when allele frequencies are distributed across more lengths. Entropy measures uncertainty in bits, and the effective allele count is the inverse Simpson concentration. A rare observation belongs to an allele-length category below the chosen frequency threshold, which defaults to one percent.

Source: src/downstream/cn_lps_stats_atarva.py, _distribution_summary; src/downstream/cn_lps_stats_atarva.md
"@

    # Slide 6: LPS
    $s = $presentation.Slides.Item(6)
    Set-TitleAndPage $s 'Longest pure segment reconstruction' 6
    Add-TextBox $s 64 108 820 45 'LPS is the longest uninterrupted run of the target motif reconstructed from ATaRVa FORMAT/DS.' 20 $BLACK $true | Out-Null
    Add-TextBox $s 72 175 110 24 'Target motif' 14 $MIDGRAY $true | Out-Null
    Add-Box $s 192 165 110 44 $LIGHTGOLD $GOLD 5 | Out-Null
    Add-TextBox $s 202 176 90 22 'CAG' 20 $BLACK $true 2 | Out-Null
    Add-TextBox $s 72 242 110 24 'DS example' 14 $MIDGRAY $true | Out-Null
    $parts = @(@('(CAG)8', $PALEGREEN, $GREEN), @('CAA', $PALEORANGE, $ORANGE), @('(CAG)5', $PALEGREEN, $GREEN))
    $x = 192
    foreach ($p in $parts) {
        Add-Box $s $x 231 125 48 $p[1] $p[2] 5 | Out-Null
        Add-TextBox $s ($x + 8) 244 109 21 $p[0] 18 $p[2] $true 2 | Out-Null
        $x += 137
    }
    Add-ArrowLine $s 310 313 585 313 $DARKGOLD | Out-Null
    Add-TextBox $s 225 299 80 24 'scan runs' 13 $MIDGRAY $true 2 | Out-Null
    Add-Box $s 605 285 210 58 $BLACK $BLACK 5 | Out-Null
    Add-TextBox $s 620 301 180 25 'LPS = 8 repeat units' 18 $WHITE $true 2 | Out-Null
    Add-LabelBox $s 72 376 250 90 'Equivalent motifs' 'Cyclic rotations and reverse-complement rotations count as the same motif.' $LIGHTGOLD $DARKGOLD 15 11.5
    Add-LabelBox $s 352 376 250 90 'Missing decomposition' 'Missing DS stays missing. A called CN=0 deletion receives LPS=0.' $PALEBLUE $BLUE 15 11.5
    Add-LabelBox $s 632 376 250 90 'Independent summaries' 'The same 21 distribution fields are calculated separately for LPS.' $PALEGREEN $GREEN 15 11.5
    Set-Notes $s @"
LPS answers a different question from total copy number. It measures the longest uninterrupted run of the target motif. The function parses the ATaRVa DS string and evaluates each decomposed component. Cyclic shifts and reverse-complement rotations are treated as equivalent motif representations. In this simplified example, an interruption separates a run of eight CAG units from a run of five, so LPS equals eight even though the complete allele contains more repeat units. Missing DS is not imputed, except for a called complete deletion with copy number zero. This is an ATaRVa DS-derived measurement, not the TRGT-LPS HMM score.

Source: src/downstream/lpsSTR_atarva.py, longest_target_lps; src/downstream/cn_lps_stats_atarva.md
"@

    # Slide 7: comparisons
    $s = $presentation.Slides.Item(7)
    Set-TitleAndPage $s 'Reference and CN-LPS comparisons' 7
    Add-SectionLabel $s 65 110 395 'CN COMPARED WITH REFERENCE COPY NUMBER' $DARKGOLD | Out-Null
    Add-TextBox $s 70 152 360 86 "Reference and non-reference fractions`r`nMean and median CN - REFCN`r`nMaximum expansion and contraction`r`nExpanded and contracted allele fractions" 16 $DARKGRAY | Out-Null
    Add-Box $s 78 284 350 68 $LIGHTGOLD $GOLD 5 | Out-Null
    Add-TextBox $s 95 298 316 25 'CN difference = observed CN - REFCN' 16 $BLACK $true 2 | Out-Null
    Add-TextBox $s 95 329 316 17 'positive: expansion     negative: contraction' 12 $DARKGOLD $true 2 | Out-Null
    Add-SectionLabel $s 500 110 395 'CN COMPARED WITH LPS FOR THE SAME ALLELE' $BLUE | Out-Null
    Add-TextBox $s 505 152 360 86 "Paired allele count`r`nMean, median, P99 and maximum CN - LPS`r`nMean and median LPS/CN ratio`r`nPure, interrupted and inconsistent fractions" 16 $DARKGRAY | Out-Null
    Add-Box $s 523 284 350 68 $PALEBLUE $BLUE 5 | Out-Null
    Add-TextBox $s 540 298 316 25 'purity ratio = LPS / CN' 18 $BLACK $true 2 | Out-Null
    Add-TextBox $s 540 329 316 17 'CN=0 alleles are excluded only from this ratio' 12.5 $BLUE $true 2 | Out-Null
    $labels = @(@('CN = LPS', 'fully pure', $PALEGREEN, $GREEN), @('LPS < CN', 'interrupted', $PALEORANGE, $ORANGE), @('LPS > CN', 'diagnostic inconsistency', $LIGHTGRAY, $MIDGRAY))
    for ($i = 0; $i -lt 3; $i++) {
        $x = 100 + $i * 275
        Add-Box $s $x 398 235 58 $labels[$i][2] $labels[$i][3] 5 | Out-Null
        Add-TextBox $s ($x + 8) 407 92 18 $labels[$i][0] 15 $labels[$i][3] $true 2 | Out-Null
        Add-TextBox $s ($x + 102) 407 122 32 $labels[$i][1] 12.5 $DARKGRAY $true 2 | Out-Null
    }
    Set-Notes $s @"
The script makes two kinds of comparison. First, it compares every observed copy number with the reference copy number for the locus. This identifies expansions, contractions and the fraction of alleles matching the reference. Second, it pairs CN and LPS from the same allele. When CN equals LPS, the measured repeat consists entirely of one uninterrupted motif run. LPS below CN indicates an interruption or additional sequence. LPS above CN is biologically unexpected and is retained as a diagnostic inconsistency. Alleles with CN zero still contribute to paired and purity counts, but the ratio excludes them because division by zero is undefined.

Source: src/downstream/cn_lps_stats_atarva.py, _cn_reference_summary and _comparison_summary
"@

    # Slide 8: genotype/HWE/QC
    $s = $presentation.Slides.Item(8)
    Set-TitleAndPage $s 'Genotype, HWE and sequencing QC' 8
    Add-LabelBox $s 65 110 250 122 'Call completeness' "Called samples and alleles`r`nDiploid and haploid calls`r`nPartial genotypes`r`nCN and LPS coverage" $LIGHTGOLD $DARKGOLD 17 13.5
    Add-LabelBox $s 345 110 250 122 'Genotype composition' "Homozygous and heterozygous samples`r`nHeterozygous sample fraction`r`nComplete diploid CN genotypes" $PALEBLUE $BLUE 17 13.5
    Add-LabelBox $s 625 110 270 122 'Measurement status' "Missing CN and LPS alleles`r`nLPS complete, partial or unavailable`r`nMeasured-depth denominator" $PALEGREEN $GREEN 17 13.5
    Add-SectionLabel $s 65 262 390 'HARDY-WEINBERG TEST' $BLACK | Out-Null
    Add-TextBox $s 75 304 370 76 "Expected heterozygosity = 1 - sum(p_i^2)`r`nTwo-sided binomial test of observed heterozygotes`r`nOnly complete diploid CN genotypes contribute" 15 $DARKGRAY | Out-Null
    Add-SectionLabel $s 500 262 395 'DEPTH AND ALLELE BALANCE' $DARKGOLD | Out-Null
    Add-TextBox $s 510 304 370 76 "Depth: mean, median, min, max and low-depth fraction`r`nAllele balance = SD1 / (SD1 + SD2)`r`nDefault accepted interval: 0.2 to 0.8" 15 $DARKGRAY | Out-Null
    Add-Box $s 65 410 830 48 $BLACK $BLACK 5 | Out-Null
    Add-TextBox $s 82 422 796 22 'HWE can reflect ancestry mixture, relatedness, biology or technical artifacts; interpret within population strata.' 15 $WHITE $true 2 | Out-Null
    Set-Notes $s @"
The QC block makes the denominator for each statistic visible. Call rate uses the selected samples, while CN and LPS coverage use called alleles. HWE uses only complete diploid CN genotypes. The code calculates expected heterozygosity from the observed CN allele frequencies and applies a two-sided binomial test to the observed number of heterozygous genotypes. This follows statSTR semantics but is not a full multiallelic exact genotype-table test. Depth and allele balance summarize the supporting evidence. The default low-depth threshold is ten, and allele-balance values outside 0.2 to 0.8 are counted as outliers.

Source: src/downstream/cn_lps_stats_atarva.py, _hwe and _qc_fields; src/downstream/cn_lps_stats_atarva.md
"@

    # Slide 9: output fields part 1
    $s = $presentation.Slides.Item(9)
    Set-TitleAndPage $s 'Output fields I: locus, CN and reference comparison' 9
    $locusFields = @('chrom', 'start', 'end', 'locus_id', 'motif', 'motif_length', 'ref_cn')
    $cnA = @('cn_min', 'cn_median', 'cn_mean', 'cn_99th_percentile', 'cn_max', 'cn_range', 'cn_variance', 'cn_stdev', 'cn_coefficient_of_variation', 'cn_iqr', 'cn_mode')
    $cnB = @('cn_unique_allele_lengths', 'cn_total_genotyped_alleles', 'cn_allele_histogram', 'cn_major_allele_frequency', 'cn_effective_allele_count', 'cn_heterozygosity', 'cn_entropy', 'cn_singleton_allele_count', 'cn_rare_allele_count', 'cn_rare_allele_fraction')
    $refFields = @('cn_reference_frequency', 'cn_non_reference_fraction', 'cn_mean_difference_from_reference', 'cn_median_difference_from_reference', 'cn_max_expansion_from_reference', 'cn_max_contraction_from_reference', 'cn_expanded_allele_fraction', 'cn_contracted_allele_fraction')
    Add-FieldList $s 50 108 160 360 'LOCUS - 7 fields' $locusFields $DARKGOLD 12.5
    Add-FieldList $s 220 108 225 360 'CN DISTRIBUTION - 21 fields' $cnA $BLUE 10.8
    Add-FieldList $s 455 108 220 360 'CN DIVERSITY - continued' $cnB $GREEN 10.6
    Add-FieldList $s 685 108 226 360 'REFERENCE - 8 fields' $refFields $ORANGE 9.6
    Add-TextBox $s 65 477 830 18 'Fields are grouped by scientific meaning; all values appear in one tab-delimited locus row.' 12.5 $MIDGRAY $true 2 | Out-Null
    Set-Notes $s @"
This is the first half of the output schema. Seven fields identify the locus and its reference copy number. The next twenty-one fields summarize the observed CN distribution. Eight additional fields describe how those copy numbers differ from the reference. The repeated prefixes make the output easier to join and analyze: cn identifies total copy-number measurements, while the next slide shows the equivalent lps fields and the comparison and QC groups.

Source: src/downstream/cn_lps_stats_atarva.py, OUTPUT_COLUMNS
"@

    # Slide 10: output fields part 2
    $s = $presentation.Slides.Item(10)
    Set-TitleAndPage $s 'Output fields II: LPS, paired comparisons and QC' 10
    $lpsFields = @('lps_min', 'lps_median', 'lps_mean', 'lps_99th_percentile', 'lps_max', 'lps_range', 'lps_variance', 'lps_stdev', 'lps_coefficient_of_variation', 'lps_iqr', 'lps_mode', 'lps_unique_allele_lengths', 'lps_total_genotyped_alleles', 'lps_allele_histogram', 'lps_major_allele_frequency', 'lps_effective_allele_count', 'lps_heterozygosity', 'lps_entropy', 'lps_singleton_allele_count', 'lps_rare_allele_count', 'lps_rare_allele_fraction')
    $cmpFields = @('cn_lps_paired_alleles', 'cn_lps_mean_difference', 'cn_lps_median_difference', 'cn_lps_99th_difference', 'cn_lps_max_difference', 'cn_lps_mean_ratio', 'cn_lps_median_ratio', 'fully_pure_allele_count', 'fully_pure_allele_fraction', 'interrupted_allele_count', 'interrupted_allele_fraction', 'lps_exceeds_cn_count', 'lps_exceeds_cn_fraction')
    $qc1 = @('vcf_total_samples', 'vcf_called_samples', 'vcf_sample_call_rate', 'vcf_called_alleles', 'diploid_called_samples', 'haploid_called_samples', 'homozygous_samples', 'heterozygous_samples', 'heterozygous_sample_fraction', 'partial_genotype_samples', 'missing_cn_alleles', 'missing_lps_alleles', 'cn_coverage', 'lps_coverage', 'lps_status')
    $qc2 = @('hwe_sample_count', 'hwep', 'depth_measured_samples', 'mean_depth', 'median_depth', 'min_depth', 'max_depth', 'low_depth_sample_count', 'low_depth_sample_fraction', 'allele_balance_measured_samples', 'mean_allele_balance', 'median_allele_balance', 'allele_balance_outlier_count', 'allele_balance_outlier_fraction')
    Add-FieldList $s 50 108 205 365 'LPS - 21 fields' $lpsFields $GREEN 9.9
    Add-FieldList $s 267 108 210 365 'CN-LPS - 13 fields' $cmpFields $BLUE 10.6
    Add-FieldList $s 489 108 205 365 'CALL QC - 15 fields' $qc1 $DARKGOLD 10.2
    Add-FieldList $s 706 108 205 365 'HWE + READ QC - 14 fields' $qc2 $ORANGE 10.2
    Add-TextBox $s 65 480 830 16 'Total schema: 7 locus + 21 CN + 8 reference + 21 LPS + 13 comparison + 29 QC = 99 fields' 12.5 $BLACK $true 2 | Out-Null
    Set-Notes $s @"
The second half contains the twenty-one LPS distribution fields, thirteen fields comparing paired CN and LPS alleles, and twenty-nine quality-control fields. Together with the first half, the output contains ninety-nine fields. Although this looks large, the prefixes keep related measurements together, and the reported denominators make missingness explicit. This is especially important because an allele can have a valid CN value but no usable DS value for LPS.

Source: src/downstream/cn_lps_stats_atarva.py, OUTPUT_COLUMNS
"@

    # Slide 11: TRTools
    $s = $presentation.Slides.Item(11)
    Set-TitleAndPage $s 'TRTools statistical foundations' 11
    Add-TextBox $s 65 108 830 38 'Local statSTR and qcSTR files preserve the original TRTools implementations; ATaRVa-specific scripts reproduce selected concepts for FORMAT/CN.' 18 $BLACK $true | Out-Null
    Add-SectionLabel $s 65 165 395 'statSTR concepts used in the combined table' $BLUE | Out-Null
    Add-TextBox $s 77 205 365 152 "Allele frequencies and allele counts`r`nNumber of observed allele lengths`r`nHeterozygosity and entropy`r`nMean, mode and variance`r`nHardy-Weinberg p-value semantics`r`nNumber of called samples" 16 $DARKGRAY | Out-Null
    Add-SectionLabel $s 500 165 395 'qcSTR concepts adapted for ATaRVa' $DARKGOLD | Out-Null
    Add-TextBox $s 512 205 365 152 "Sample and chromosome call rates`r`nDifference from the reference distribution`r`nReference-bias visualization`r`nQuality summaries in the standalone qcSTR scripts`r`n`r`nThe combined script adds its own DP and SD-based QC fields." 16 $DARKGRAY | Out-Null
    Add-Box $s 65 395 830 64 $LIGHTGOLD $GOLD 5 | Out-Null
    Add-TextBox $s 82 409 796 38 'No TRTools module is imported by cn_lps_stats_atarva.py. The formulas were reimplemented for ATaRVa CN values and documented against statSTR semantics.' 15 $BLACK $true 2 | Out-Null
    Set-Notes $s @"
TRTools provides the statistical foundation for part of this work. The repository includes the original statSTR and qcSTR Python files as well as ATaRVa-native adaptations. statSTR supplies the established concepts for allele frequency, heterozygosity, entropy, mode, variance and HWE reporting. qcSTR supplies the broader QC framing used by the standalone ATaRVa QC script. The combined CN/LPS script does not import TRTools directly. Instead, it reimplements the required calculations for ATaRVa copy-number values. Its depth and allele-balance summaries are project-specific additions rather than direct qcSTR outputs.

Sources: src/downstream/statSTR.py; src/downstream/qcSTR.py; src/downstream/statSTR_atarva.py; src/downstream/qcSTR_atarva.py; src/downstream/cn_lps_stats_atarva.md
TRTools: https://github.com/gymreklab/TRTools
"@

    # Slide 12: TRExplorer / project extensions
    $s = $presentation.Slides.Item(12)
    Set-TitleAndPage $s 'TRExplorer definitions and project extensions' 12
    Add-SectionLabel $s 65 110 395 'TRExplorer / Broad str-analysis alignment' $DARKGOLD | Out-Null
    Add-TextBox $s 78 151 365 170 "TRExplorer v2 supplies the locus catalogue and motifs.`r`n`r`nlpsSTR_atarva.py explicitly follows TRExplorer/str-analysis summaries:`r`n- NumPy median`r`n- NumPy P99`r`n- population stdev, ddof=0`r`n- smallest mode when tied`r`n- allele histogram" 15 $DARKGRAY | Out-Null
    Add-SectionLabel $s 500 110 395 'Extensions implemented in this project' $GREEN | Out-Null
    Add-TextBox $s 513 151 365 170 "ATaRVa DS parsing and motif-aware LPS`r`nCN and LPS summaries in the same row`r`nReference expansion and contraction fields`r`nCN-LPS purity and interruption metrics`r`nRare and singleton allele summaries`r`nExplicit missingness, depth and allele balance`r`nPhantom-LPM schema repair" 15 $DARKGRAY | Out-Null
    Add-Box $s 65 355 830 86 $BLACK $BLACK 5 | Out-Null
    Add-TextBox $s 82 369 796 24 'Recommended attribution' 14 $GOLD $true 2 | Out-Null
    Add-TextBox $s 82 392 796 36 '"Adapted to match TRExplorer / str-analysis summary definitions and extended for ATaRVa CN and DS."' 14 $WHITE $true 2 | Out-Null
    Add-TextBox $s 65 452 830 34 'Interpretation limits: allele denominators can differ; HWE is population-sensitive; LPS is DS-derived rather than a TRGT-LPS HMM score.' 13 $MIDGRAY $true 2 | Out-Null
    Set-Notes $s @"
TRExplorer contributes both the catalogue used for genotyping and conventions used for the LPS population summaries. The local lpsSTR_atarva script states that it follows current TRExplorer and Broad str-analysis definitions for the median, 99th percentile, population standard deviation and tie handling for the mode. The combined script imports its parsing and LPS functions and then extends the output substantially. The safest attribution is that this work was adapted to match TRExplorer and str-analysis summary definitions, then extended for ATaRVa CN and DS. The repository does not document a line-for-line copy from one upstream source file.

Sources: src/downstream/lpsSTR_atarva.py; src/downstream/cn_lps_stats_atarva.py; src/downstream/plot_database_correlations.R; data/DATA_DESCRIPTION.md
TRExplorer catalog: https://github.com/broadinstitute/trexplorer-catalog
Broad str-analysis: https://github.com/broadinstitute/str-analysis
"@

    $presentation.Save()

    foreach ($slide in $presentation.Slides) {
        $png = Join-Path $PreviewDir ("slide-{0:D2}.png" -f $slide.SlideIndex)
        $slide.Export($png, 'PNG', 1600, 900)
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

