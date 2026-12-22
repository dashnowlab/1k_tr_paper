# Scientific definitions and validation

`cn_lps_stats_atarva.py` summarizes three allele measurements:

- **CN** is the total repeat copy number reported in ATaRVa `FORMAT/CN`.
- **LPS** is the longest uninterrupted target-motif run reconstructed from
  ATaRVa `FORMAT/DS`. Cyclic motif rotations and reverse-complement rotations
  are treated as equivalent. This is an ATaRVa-DS-derived measurement, not the
  TRGT-LPS HMM score.
- **Danzi LPS** is the longest exact repeated segment found by the released
  Danzi algorithm in the REF/ALT sequence selected by `FORMAT/GT`. The search
  first evaluates `INFO/MOTIF` and can then identify a novel repeated k-mer.

Missing DS is not imputed, except that a called allele with CN zero is assigned
LPS zero. Consequently, CN and LPS denominators can differ. The table reports
those denominators and missing counts explicitly.

The original `lps_*` columns remain in target-motif copies. The appended
`atarva_lps_bp_*` columns multiply those values by the target motif length, and
the appended `danzi_lps_bp_*` columns are natively measured in base pairs.
Only these explicit base-pair columns are used for ATaRVa-Danzi agreement.

## Statistical methods and source code

### Population-level variation at tandem repeats

For each allele, we extracted the repeat copy number (CN) from the ATaRVa
genotype call and used the motif decomposition to measure the longest pure
segment (LPS). We defined the LPS as the longest uninterrupted run of the
catalogue motif, allowing for cyclic rotations of the motif and its reverse
complement. If the decomposition was unavailable, we treated LPS as missing
except for complete deletions (CN = 0), for which we assigned an LPS of zero.

We also estimated LPS directly from allele sequences using the Danzi
algorithm, which can identify motifs other than the catalogue motif. Among
alleles measured by both methods, we calculated the mean absolute difference
in LPS length (bp) and the proportion for which the canonical motifs agreed.

At each locus, we summarized the distribution of CN and the two distributions
of LPS length separately. We counted each allele with an available measurement
once, including both alleles of homozygous individuals. Following TRExplorer
and STR-analysis, we recorded the frequency of each distinct value and
calculated the mean, median, mode, population standard deviation, minimum,
maximum and 99th percentile. We also calculated the fractions of alleles
with higher and lower copy numbers than the GRCh38 reference allele.

### Allelic diversity and Hardy–Weinberg equilibrium

For each distribution, we calculated expected heterozygosity as
$1-\sum_i p_i^2$ and Shannon entropy as $-\sum_i p_i\log_2 p_i$, where
$p_i$ is the frequency of the observed copy number or LPS length $i$.

To assess Hardy–Weinberg equilibrium, we restricted the analysis to individuals
with complete diploid CN genotypes at each locus. We classified individuals
as homozygous if both alleles had the same CN. Following TRTools, we used a
two-sided binomial test with the observed number of homozygotes as the
success count and the sum of squared CN allele frequencies in these individuals
as the expected probability of homozygosity.

### Implementation references

Step 4 of the [TRExplorer workflow](https://github.com/broadinstitute/TRExplorer/blob/a000eb757875ab95ecc7037c92875d0e055e9a26/data-prep/generate_lps_tables.sh)
calls the [STR-analysis histogram script](https://github.com/broadinstitute/str-analysis/blob/f00a0aa49e67f6d6988396301677c6cfac306983/str_analysis/convert_multisample_LPS_table_to_allele_frequency_histograms.py).
The local [LPS script](lpsSTR_atarva.py) records this attribution in its
opening docstring, dating to project commit `ae3576f`. The upstream links
pin reference snapshots for comparison. The exact revisions consulted during
the original development are unknown.

| Statistics | Source and local implementation |
| --- | --- |
| Median, 99th percentile, population SD, mode, minimum, maximum and called allele count | STR-analysis `compute_allele_size_statistics()`. Our `_distribution_summary()` uses NumPy median, linear percentile interpolation, SD with `ddof=0`, and the smallest tied mode. |
| Mean, distinct allele lengths and histogram | STR-analysis `compute_row()` and `compute_histograms()`. Our `_distribution_summary()` and `_histogram()` count each observed allele once, including both copies of a homozygote. |
| Heterozygosity, Shannon entropy and HWE | [TRTools utilities](https://github.com/gymrek-lab/TRTools/blob/f8ef1e96d7d4cac187217543aca5562eba126623/trtools/utils/utils.py). Our `_hwe()` treats each distinct CN as an allele. See the [TRTools paper](https://doi.org/10.1093/bioinformatics/btaa736). |
| Effective allele count, coefficient of variation and reference-relative changes | The local [combined script](cn_lps_stats_atarva.py) computes inverse Simpson concentration, population SD divided by the mean, and gains and losses relative to `ref_cn`. |

These comparisons concern the summary formulas for equivalent allele inputs.
The local pipeline obtains LPS values from ATaRVa decomposition strings and
the [Danzi sequence algorithm](compare_lps_atarva_danzi.py). Differences in
allele selection, measurement units, missing calls and output rounding can
affect comparisons with published tables.

## ATaRVa-Danzi agreement

Danzi is run once per distinct allele sequence within each locus and reused for
all samples carrying that sequence. `danzi_lps_motif_histogram` records which
motif Danzi selected; the canonical histogram reduces exact composite motifs
and treats cyclic rotations and reverse complements as equivalent.

Agreement fields use only alleles measurable by both methods:

- Difference is `Danzi LPS bp - ATaRVa LPS bp`.
- Mean absolute difference ignores direction.
- Exact agreement compares base-pair LPS values.
- Canonical-motif agreement compares the ATaRVa target motif with the motif
  selected by Danzi after canonicalization.
- A high numeric correlation must not be interpreted as method agreement when
  canonical motifs differ. Such loci should be reported as a separate stratum.

Danzi values are missing for symbolic alleles and allele indexes without an
available sequence. The `danzi_lps_coverage` and `danzi_lps_status` fields make
that denominator explicit.

## Distribution definitions

All CN and LPS distribution statistics use observed alleles, rather than
samples, as their denominator.

- Percentiles use NumPy's default linear interpolation (Hyndman-Fan type 7).
- Variance and standard deviation describe the observed allele population and
  therefore use `ddof=0` (division by N).
- Coefficient of variation is the unitless population standard deviation
  divided by the arithmetic mean. It is missing (`.`) when the mean is zero.
- A tied mode is resolved to the smallest allele length.
- Heterozygosity is `1 - sum(p_i^2)`.
- Entropy is Shannon entropy in bits: `-sum(p_i * log2(p_i))`.
- Effective allele count is the inverse Simpson concentration:
  `1 / sum(p_i^2)`.
- `singleton_allele_count` counts distinct allele-length categories observed
  exactly once.
- `rare_allele_count` counts allele observations belonging to categories with
  frequency strictly below `--rare-allele-threshold` (default 0.01).
- LPS/CN ratios exclude CN-zero alleles because their ratio is undefined. They
  remain included in the paired-allele and purity counts.

Distribution summaries use at most six digits after the decimal point.
`hwep` uses scientific notation with 17 significant digits to preserve small
p-values from SciPy's two-sided `binomtest`. See the
[precision and migration notes](README.md#hwe-p-values-and-precision).

## HWE definition and interpretation

`hwep` follows statSTR/TRTools semantics: it is a two-sided binomial test of
the observed number of homozygous diploid genotypes against the expected
homozygosity (sum of squared CN allele frequencies). Only complete
diploid CN genotypes contribute. `hwe_sample_count` reports that denominator.

This is not a full multi-allelic exact genotype-table test. HWE is also
sensitive to population mixture, relatedness, selection, technical artifacts,
and sex-chromosome ploidy. For biological interpretation, calculate it within
appropriate ancestry/population strata and treat loci with small sample counts
carefully.

## QC definitions

- Call rate uses selected samples as the denominator.
- CN and LPS coverage use called alleles as the denominator.
- Low depth is `DP < --low-depth-threshold` (default 10).
- Allele balance is `SD[0] / (SD[0] + SD[1])` when at least two support values
  are present and their sum is positive. The default outlier interval is
  `[0.2, 0.8]`; values exactly on either boundary are not outliers.
- `lps_exceeds_cn_count` is retained as a diagnostic inconsistency count. An
  LPS longer than total CN is biologically unexpected and should be inspected.
