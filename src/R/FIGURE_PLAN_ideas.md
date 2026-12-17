# Population tandem-repeat manuscript figure plan

How do tandem-repeat diversity, allele lengths, and allele frequencies vary with genomic region, motif size, and superpopulation? The panels below are planned analyses. Lower diversity in coding sequence is a hypothesis to test.

## Figure 1. Loci and samples represented in the analysis

Place A and B side by side. Use the same callable loci and log10 count scale for both, with ticks labeled in counts (1, 10, 100, …). Label empty bins with a zero.

| Panel | Plot | Axes and interpretation |
| --- | --- | --- |
| A | Locus counts by motif size | X = 1, 2, 3, 4, 5, 6, 7–10, 11+ bp. Y = number of callable loci pooled across regions. |
| B | Locus counts by genomic category | X = promoter, 5′ UTR, CDS, 3′ UTR, noncoding-transcript exon, intron, intergenic. Y = number of callable loci pooled across motif sizes. A and B should sum to the same total. |
| C | Locus density | Use the categories and order from B. Divide each count by the Mb of callable genomic territory assigned to that category. This requires a callable-region mask as well as the annotation. |
| D | Callability by superpopulation | Show the distribution of per-locus sample call rates (`vcf_sample_call_rate`, as a percentage) within each group. Label each group with its sample count and evaluate the same loci across groups. |
| E (proposed) | Reference repeat-tract lengths | Use the motif-size bins from A. Plot the median and spread of reference tract length in bp on a log scale. Estimate length as `ref_cn × motif_length`. |

## Figure 2. Copy-number diversity

- **A. Heterozygosity.** For each region, plot median `cn_heterozygosity` and its interquartile range by motif size, weighting each locus equally. This statistic estimates the probability that two sampled alleles differ in copy number.
- **B. Invariant loci.** Show the percentage of loci with zero CN heterozygosity in each region and motif-size group. Count loci with sufficient CN observations and report the denominator for each group.
- **C. Matched coding comparison.** Compare locus-level heterozygosity for trinucleotide repeats in CDS and introns within similar `ref_cn` ranges.

## Figure 3. Frequency, size, and direction of reference-relative changes

- **A. Frequency.** Plot the distribution of `cn_expanded_allele_fraction` by region and motif size. The numerator counts alleles with CN strictly greater than the GRCh38 reference CN. The denominator counts alleles with measured CN. Include loci with zero expanded alleles.
- **B. Size.** Plot expansion frequency against median gain among expanded alleles, one point per locus. From `cn_allele_histogram`, take the count-weighted median of positive `CN − ref_cn` values. Report the gain in copies and multiply by motif length for bp. Report how many loci have at least one expanded allele. An optional upper-tail summary is `(cn_99th_percentile − ref_cn) × motif_length`.
- **C. Direction.** Plot `cn_contracted_allele_fraction` on x and `cn_expanded_allele_fraction` on y. A diagonal marks equal frequencies. These comparisons describe allele lengths relative to GRCh38. Estimating mutation rates would require transmission or ancestral-state information.

## Figure 4. Population-specific allele frequencies

- **A. Selected loci.** Plot copy number on x and within-superpopulation allele frequency on y. Use aligned panels with the same axes, mark the reference CN, and show the measured allele count for each population.
- **B. Across loci.** Plot the cumulative distribution of locus-level expansion frequency for each superpopulation. Start with separate panels for autosomal trinucleotide repeats in CDS and introns. Include zero frequencies.
- **C. Same-locus comparison.** For a population pair, plot the expansion frequency at each locus in one population against its frequency in the other. Add an equal-frequency diagonal and use point density if there is substantial overlap.

## Figure 5. Enhancer overlap and gene constraint

- **A. Enhancer overlap within genomic regions.** Add a separate flag for overlap with a GRCh38 ENCODE enhancer-like element. Keep the original region label so an intronic repeat can also be enhancer-positive. Within each region, plot side-by-side distributions of locus-level CN heterozygosity, CN entropy, and expanded-allele fraction for repeats with and without overlap. Start with introns, stratify by motif size, and compare loci of similar reference length and callability. Show locus counts and record the annotation release, element classes, and tissue scope. Interpret differences as associations.
- **B. Gene constraint and repeat diversity.** Start with CDS repeats assigned unambiguously to one gene. Join a versioned gnomAD constraint table by gene identifier. Plot median CN entropy and heterozygosity by LOEUF decile, then repeat with pLI bins (proposed: <0.1, 0.1 to <0.9, and ≥0.9). Lower LOEUF and higher pLI indicate greater loss-of-function constraint. Define LOEUF deciles over scored genes before joining repeats. Show both gene and locus counts, report missing scores, and resample by gene for uncertainty intervals.
- **C. Gene constraint and HWE.** Reuse those bins to plot the fraction of eligible loci flagged by the Figure 6 analysis within each superpopulation. Show the number tested and compare groups with similar diploid sample counts.

## Figure 6. Loci showing departures from Hardy–Weinberg equilibrium

- **Test definition.** First validate the script's heterozygote-count binomial test against the intended HWE method. Calculate HWE within superpopulations using autosomal loci and complete diploid CN genotypes. Record the minimum sample count and treatment of monomorphic loci before testing.
- **A. P-value distributions.** Plot histograms of raw HWE p-values by motif-size bin, then by genomic region, with the number tested in each panel. Discrete p-values and small genotype counts affect the shape.
- **B. Frequency of departures.** As a proposed rule, apply Benjamini–Hochberg correction across all eligible loci within each superpopulation before grouping for plots. Show the percentage with adjusted p < 0.05 by motif size and genomic region, alongside the numerator and denominator.
- **C. Direction and QC.** Plot observed minus expected heterozygosity for flagged loci, using the same complete diploid genotypes for both estimates. Distinguish excess from deficit and examine call rate, depth, and allele balance at outliers before biological interpretation.

## Inputs and decisions before plotting

- Use one GRCh38 annotation release. Define the promoter window relative to the strand-aware transcription start site (1 kb upstream is a candidate). Document how transcript disagreements, overlapping categories, and repeats crossing boundaries are resolved. Verify that every locus counted in Figure 1A receives exactly one category in 1B. An optional all-exon summary can aggregate the exonic categories separately.
- Join VCF sample IDs to superpopulation metadata. Use [statSTR_atarva.py](../downstream/statSTR_atarva.py) with group sample lists, `--sample-prefixes`, `--afreq`, and `--acount` for population allele distributions. Run [cn_lps_stats_atarva.py](../downstream/cn_lps_stats_atarva.py) once per group with `--samples` for group-specific diversity, call rates, and expansion fractions. Join outputs by `locus_id`.
- Define callability and minimum measured allele counts before comparisons. Use the same eligible loci across populations and report group-specific denominators. See the [metric definitions](../downstream/cn_lps_stats_atarva.md) for coverage and missingness.

## Supplementary analyses

- Repeat the diversity plots with `cn_entropy` to examine how rare copy-number alleles contribute to diversity.
- Within a motif-size class, compare canonical motif families across regions at similar reference CN. Group cyclic rotations and reverse complements.
- For repeats fully contained in CDS, estimate the fraction of length-changing alleles whose length difference is divisible by three. Use sequence-resolved REF/ALT lengths and compare with intronic repeats of the same motif size. Di- and tetranucleotide repeats distinguish single-copy changes from changes that preserve the reading frame.
