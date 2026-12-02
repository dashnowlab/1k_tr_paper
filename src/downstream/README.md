# ATaRVa CN and LPS statistics

`cn_lps_stats_atarva.py` reads an ATaRVa merged VCF once and writes one
extended per-locus table containing CN statistics, DS-derived ATaRVa LPS,
sequence-derived Danzi LPS, method-agreement fields, coefficient of variation,
genotype summaries, HWE, depth, and allele-balance QC.

## Requirements

- Python 3.10 or newer
- NumPy

From PowerShell, install the Python dependencies if they are not already
available:

```powershell
python -m pip install numpy
```

## Run the script

Open PowerShell and move to the repository:

```powershell
Set-Location "C:\Users\aelbay\OneDrive - The University of Colorado Denver\Desktop\Work\Projects\1k_tr_paper"
```

Run the complete analysis using a merged ATaRVa VCF:

```powershell
python .\src\downstream\cn_lps_stats_atarva.py `
  --vcf "PATH\TO\merged.atarva.vcf.gz" `
  --out ".\data\1000g_output\cn_lps_stats_with_danzi.tsv"
```

For a quick test using only the first 100 loci:

```powershell
python .\src\downstream\cn_lps_stats_atarva.py `
  --vcf "PATH\TO\merged.atarva.vcf.gz" `
  --out ".\data\1000g_output\cn_lps_stats_with_danzi_test.tsv" `
  --numrecords 100
```

Replace `PATH\TO\merged.atarva.vcf.gz` with the full path to the input VCF.
The output is written under `data\1000g_output`.

## Input assumptions

The input must be an ATaRVa VCF with sample-level `GT`, `CN`, `DS`, `DP`, and
`SD` FORMAT values. The script repairs the known merged-VCF case where `LPM`
appears in the record FORMAT but has no header declaration or sample value.

The original `lps_*` columns are calculated from the ATaRVa motif-decomposition
field (`DS`) and remain in motif-copy units for backward compatibility. New
`atarva_lps_bp_*` columns express those values in base pairs. New
`danzi_lps_bp_*` columns apply the Danzi algorithm to the REF/ALT sequence
selected by `GT`. Neither measurement is a TRGT-LPS HMM score.

The appended method-comparison fields report exact base-pair agreement and
canonical-motif agreement. This distinction is important when Danzi selects a
long catalogue motif but ATaRVa describes a shorter nested repeat. Missing DS
is retained as missing rather than imputed, except that a called complete
deletion with CN zero receives LPS zero. Symbolic or unavailable REF/ALT allele
sequences remain missing for Danzi.

See [cn_lps_stats_atarva.md](cn_lps_stats_atarva.md) for formulas, denominators,
HWE interpretation, and scientific limitations.

## Compare native ATaRVa and Danzi LPS

`compare_lps_atarva_danzi.py` writes one row per locus with matched population
statistics for two LPS measurements:

- **ATaRVa:** native `FORMAT/LPM` motif and `FORMAT/LPS` copy count.
- **Danzi:** the released `AoU_TRs_PLVI_Manuscript/scripts/calculateLPS.py`
  algorithm applied to the allele sequence selected by `GT` from `REF/ALT`.

Run the full comparison (optionally restricting to a catalog motif-size range, e.g. 2–10 bp):

```powershell
python .\src\downstream\compare_lps_atarva_danzi.py `
  --vcf ".\data\1000g_output\merged.atarva.vcf.gz" `
  --out ".\data\1000g_output\atarva_danzi_lps_by_locus.tsv.gz" `
  --min-motif-size 2 `
  --max-motif-size 10
```

`--min-motif-size` and `--max-motif-size` filter loci by `INFO/MOTIF` length (`catalog_motif_length`, inclusive) without altering Danzi's `calculateLPS.py` search algorithm.

Smoke-test the first ten loci:

```powershell
python .\src\downstream\compare_lps_atarva_danzi.py `
  --vcf ".\data\1000g_output\merged.atarva.vcf.gz" `
  --out ".\data\1000g_output\atarva_danzi_lps_smoke.tsv" `
  --numrecords 10
```

The table reports base-pair, raw-motif-copy and canonical-primitive-motif-copy
summaries. Direct agreement fields use only alleles measurable by both methods.
ATaRVa homozygous calls that store one `LPM`/`LPS` value are duplicated only
when both called `GT` indexes are identical.
