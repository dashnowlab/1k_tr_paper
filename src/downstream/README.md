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

## Run from the repository root

Open PowerShell and change to the project directory:

```powershell
Set-Location "C:\Users\aelbay\OneDrive - The University of Colorado Denver\Desktop\Work\Projects\1k_tr_paper"
```

Run the complete CN/LPS analysis:

```powershell
python .\src\downstream\cn_lps_stats_atarva.py `
  --vcf ".\data\1000g_output\1000g_ont_test.vcf" `
  --out ".\data\1000g_output\1000g_ont_test.cn_lps_extended.tab"
```

The resulting table is:

```text
data\1000g_output\1000g_ont_test.cn_lps_extended.tab
```

The `data/1000g_output/` directory is ignored by Git, so generated tables and
the large input VCF will not be committed accidentally.

## Run from the downstream directory

The script can also be run while the current directory is `src/downstream`:

```powershell
Set-Location .\src\downstream

python .\cn_lps_stats_atarva.py `
  --vcf "..\..\data\1000g_output\1000g_ont_test.vcf" `
  --out "..\..\data\1000g_output\1000g_ont_test.cn_lps_extended.tab"
```

Keep `lpsSTR_atarva.py` and `compare_lps_atarva_danzi.py` in the same directory
as `cn_lps_stats_atarva.py`. The combined script imports shared VCF/DS parsing
from the former and the validated Danzi search and motif canonicalization from
the latter.

## Command-line options

Show the complete help message:

```powershell
python .\src\downstream\cn_lps_stats_atarva.py --help
```

Important options:

| Option | Default | Description |
|---|---:|---|
| `--vcf PATH` | required | Input ATaRVa merged `.vcf`, `.vcf.gz`, or `.vcf.bgz`. |
| `--out PATH` | required | Output `.tab` or `.tsv` file. If neither extension is supplied, `.tab` is added. |
| `--samples PATH` | all samples | Text file containing one exact VCF sample name per line. |
| `--numrecords N` | all loci | Process only the first `N` VCF records. Useful for a smoke test. |
| `--rare-allele-threshold X` | `0.01` | An allele category is rare when its frequency is strictly below `X`. |
| `--low-depth-threshold X` | `10` | A measured sample is low depth when `DP < X`. |
| `--allele-balance-min X` | `0.2` | Lower bound of the accepted allele-balance interval. |
| `--allele-balance-max X` | `0.8` | Upper bound of the accepted allele-balance interval. |

## Quick smoke test

Process only the first ten loci and write a temporary output table:

```powershell
python .\src\downstream\cn_lps_stats_atarva.py `
  --vcf ".\data\1000g_output\1000g_ont_test.vcf" `
  --out ".\data\1000g_output\cn_lps_smoke_test.tab" `
  --numrecords 10
```

The terminal summary reports the number of processed loci, called alleles, CN
measurements, LPS measurements, and repaired phantom-LPM schemas. A successful
run exits with code zero.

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
