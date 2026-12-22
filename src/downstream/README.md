# ATaRVa CN and LPS statistics

`cn_lps_stats_atarva.py` reads an ATaRVa merged VCF once and writes one
extended per-locus table containing CN statistics, DS-derived ATaRVa LPS,
sequence-derived Danzi LPS, method-agreement fields, coefficient of variation,
genotype summaries, HWE, depth, and allele-balance QC.

## Requirements

- Python 3.10 or newer
- NumPy
- SciPy 1.7 or newer for the HWE binomial test

From PowerShell, install the Python dependencies if they are not already
available:

```powershell
python -m pip install numpy "scipy>=1.7"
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

## Batch processing on Slurm

From the repository root, activate the Python environment with NumPy and
SciPy. Launch with Bash on a shared filesystem accessible from compute nodes.

```bash
bash src/downstream/run_cn_lps_batch.sh \
  --vcf /path/to/merged.vcf.gz \
  --out /path/to/output/merged_cn_lps_stats.tsv \
  --chunk-size 10000 \
  --max-jobs 40 --mem 2G
```

The launcher returns the split job ID and a unique temporary directory
beside the requested output. The split job reads a plain or gzipped VCF
once and submits a worker array and an after-success merge job. All stages
request partition `acpu`, QoS `cpu-normal`, one CPU, 2 GB and two hours per task.
Compute nodes must support `sbatch`. The defaults above give 500 tasks for
5 million loci. Keep the task count within the cluster's array size limit.
The launcher forwards `--samples` and the four threshold options to each worker.

Monitor with `squeue -u "$USER"`. The temporary directory contains compressed
VCFs, per-task TSVs, a record-count manifest and logs. Allow disk space for
all chunks plus a second copy of the TSV during merging. The merge checks
headers and record counts in chunk order and publishes one TSV using a hard
link. Use a new output filename. Successful publication removes the temporary
directory. On failure, inspect `logs/split.log`, `logs/<arrayID>_<taskID>.log`
and `logs/merge.log` in the retained directory.

### Manual recovery

Wait for all jobs in the batch to finish. Use the original batch directory
printed at launch. For example, after a memory failure, request 4 GB per job:

```bash
bash src/downstream/run_cn_lps_batch.sh \
  --resume /path/to/output/tmp_cn_lps.ABC12345 --mem 4G
```

The launcher checks active jobs using Slurm comments. Each resume reuses
the original input and output paths, chunk size, sample path and thresholds.
Keep the input, sample file and analysis code consistent across attempts.
Only `--mem` and `--max-jobs` can be overridden on resume. They default to
2G and 40 on each invocation. Retries are manual.

An interrupted split restarts from the beginning. After a completed split,
resume checks TSV headers, field counts and record counts, resubmits missing
or invalid chunks and merges in chunk order. If every chunk passes, it submits
only the merge after validation. Successful runs remove all temporary files
and logs. Run `bash src/downstream/test_cn_lps_batch.sh` from the repository
root for a local simulation of the scheduler.

## HWE p-values and precision

Hardy–Weinberg equilibrium was assessed at each tandem-repeat locus following
the [TRTools binomial test](https://github.com/gymrek-lab/TRTools/blob/master/trtools/utils/utils.py#L280).
Only individuals with complete diploid copy-number genotypes were included.
Expected homozygosity was calculated as $\sum_i p_i^2$, where $p_i$ is the
frequency of each distinct repeat copy-number allele among those individuals.
SciPy's two-sided `binomtest` used the observed number of homozygotes as the
success count, the number of eligible individuals as the trial count, and
expected homozygosity as the success probability.

`hwe_sample_count` gives the number tested. With no eligible genotypes,
`hwep` is `.`. The separate `cn_heterozygosity` statistic uses all measured CN alleles.

The TSV writes `hwep` in scientific notation with 17 significant digits to
preserve the computed double-precision value. For example, a p-value near
`5.52e-08` previously rounded to `0` at six decimal places. Read this column
as numeric and treat `.` as missing. Use the unrounded values for multiple
testing and log-scale plots. Extremely small probabilities can still underflow
to zero in floating-point arithmetic.

To regenerate older tables, rerun the command above on the original merged
VCF with the same sample selection and a new output filename. Reformatting
an old TSV cannot recover discarded digits.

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
