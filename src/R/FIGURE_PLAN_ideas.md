# Population tandem-repeat manuscript figure plan

How do tandem-repeat diversity, allele lengths, and allele frequencies vary with genomic region, motif size, and superpopulation? The panels below are planned analyses. Lower diversity in coding sequence is a hypothesis to test.

## Figure 1. Loci and samples represented in the analysis

**Plot types.** Place log-scale count bars side by side (A–B). Use horizontal bars for density (C) and box plots for call rate and reference tract length (D–E).

Place A and B side by side. Use the same callable loci and log10 count scale for both, with ticks labeled in counts (1, 10, 100, …). Label empty bins with a zero.

| Panel | Plot | Axes and interpretation |
| --- | --- | --- |
| A | Locus counts by motif size | X = 1, 2, 3, 4, 5, 6, 7–10, 11+ bp. Y = number of callable loci pooled across regions. |
| B | Locus counts by genomic category | X = promoter, 5′ UTR, CDS, 3′ UTR, noncoding-transcript exon, intron, intergenic. Y = number of callable loci pooled across motif sizes. A and B should sum to the same total. |
| C | Locus density | Use the categories and order from B. Divide each count by the Mb of callable genomic territory assigned to that category. This requires a callable-region mask as well as the annotation. |
| D | Callability by superpopulation | Show the distribution of per-locus sample call rates (`vcf_sample_call_rate`, as a percentage) within each group. Label each group with its sample count and evaluate the same loci across groups. |
| E (proposed) | Reference repeat-tract lengths | Use the motif-size bins from A. Plot the median and spread of reference tract length in bp on a log scale. Estimate length as `ref_cn × motif_length`. |

## Figure 2. Copy-number diversity

**Plot types.** Use heatmaps by genomic region and motif size (A–C) and paired points with interquartile ranges (D). Panels A and C share a colour scale. Each locus contributes once.

- **A. Overall diversity.** Plot mean `cn_heterozygosity` across all eligible loci, including invariant loci.
- **B. Invariant loci.** Show the percentage of loci with zero CN heterozygosity in each region and motif-size group. Count loci with sufficient CN observations and report the denominator for each group.
- **C. Diversity at polymorphic loci.** Plot median `cn_heterozygosity` among loci with positive heterozygosity. Report the count and quartiles in the panel table.
- **D. Trinucleotide repeats.** Compare median heterozygosity and interquartile ranges in CDS and introns, including invariant loci. Group reference copy numbers into ≤4, (4, 6], (6, 8], (8, 10] and >10.

## Figure 3. Reference-relative allele lengths and repeat interruptions

**Plot types.** Use 100% stacked bars (A), faceted box plots (B), and locus-level scatterplots (C–E). For dense panels, use hexagonal bins colored by locus count. Include an equality diagonal in D.

- **A. How representative is GRCh38?** Compare `ref_cn` with the allele counts in `cn_allele_histogram` at each callable locus. Classify the reference CN as the sole most common allele, tied for most common, observed at a lower frequency, or unobserved. Use a stacked bar for each Figure 1A motif-size bin and report the number of loci with measured CN. Determine ties from the counts.
- **B. Expansion frequency.** Plot the distribution of `cn_expanded_allele_fraction` by region and motif size. The numerator counts alleles with CN strictly greater than the GRCh38 reference CN. The denominator counts alleles with measured CN. Include loci with zero expanded alleles. Repeat the CDS–intron comparison among loci where the reference CN is the sole most common allele and compare it with the result for all eligible loci.
- **C. Expansion size.** Plot expansion frequency against median gain among expanded alleles, one point per locus. From `cn_allele_histogram`, take the count-weighted median of positive `CN − ref_cn` values. Report the gain in copies and multiply by motif length for bp. Report how many loci have at least one expanded allele. An optional upper-tail summary is `(cn_99th_percentile − ref_cn) × motif_length`.
- **D. Direction.** Plot `cn_contracted_allele_fraction` on x and `cn_expanded_allele_fraction` on y. A diagonal marks equal frequencies. These comparisons describe allele lengths relative to GRCh38. Estimating mutation rates would require transmission or ancestral-state information.
- **E. Are interruptions associated with CN diversity?** Plot locus-level `interrupted_allele_fraction` on x and `cn_heterozygosity` on y in separate STR and VNTR panels. Prespecify the STR/VNTR cutoff and minimum paired CN/LPS coverage. Compare loci of similar motif size and reference tract length within each panel. Report locus counts and the distribution of paired allele counts. Interpret the relationship as a cross-locus association.

## Figure 4. Population-specific allele frequencies

**Plot types.** Use aligned allele-frequency bars (A), cumulative distribution curves (B), and a frequency-versus-frequency scatterplot with a diagonal and linear axes including zero (C). An optional supplement could show ranked stacked bars per person within each population, partitioning called alleles into gains and losses relative to GRCh38 on a common locus set.

- **A. Selected loci.** Plot copy number on x and within-superpopulation allele frequency on y. Use aligned panels with the same axes, mark the reference CN, and show the measured allele count for each population.
- **B. Across loci.** Plot the cumulative distribution of locus-level expansion frequency for each superpopulation. Start with separate panels for autosomal trinucleotide repeats in CDS and introns. Include zero frequencies.
- **C. Same-locus comparison.** For a population pair, plot the expansion frequency at each locus in one population against its frequency in the other. Add an equal-frequency diagonal and use point density if there is substantial overlap.

## Figure 5. Enhancer overlap, gene constraint, and pathway enrichment

**Plot types.** Use side-by-side box plots for enhancer overlap (A) and binned dot plots for constraint (B–C). For B, show gene-resampled intervals and optionally facet by CDS, 5′ UTR, 3′ UTR, and intron on shared axes. For D, use a horizontal pathway dot plot with fold enrichment on x and contributing gene count as dot size.

- **A. Enhancer overlap within genomic regions.** Add a separate flag for overlap with a GRCh38 ENCODE enhancer-like element. Keep the original region label so an intronic repeat can also be enhancer-positive. Within each region, plot side-by-side distributions of locus-level CN heterozygosity, CN entropy, and expanded-allele fraction for repeats with and without overlap. Start with introns, stratify by motif size, and compare loci of similar reference length and callability. Show locus counts and record the annotation release, element classes, and tissue scope. Interpret differences as associations.
- **B. Gene constraint and repeat diversity.** Start with CDS repeats assigned unambiguously to one gene. Join a versioned gnomAD constraint table by gene identifier. Plot median CN entropy and heterozygosity by LOEUF decile, then repeat with pLI bins (proposed: <0.1, 0.1 to <0.9, and ≥0.9). Lower LOEUF and higher pLI indicate greater loss-of-function constraint. Define LOEUF deciles over scored genes before joining repeats. Show both gene and locus counts, report missing scores, and resample by gene for uncertainty intervals.
- **C. Gene constraint and HWE.** Reuse those bins to plot the fraction of eligible loci with a significant locus-wide `hwep`. Proposed threshold: Benjamini–Hochberg adjusted p < 0.05 across eligible loci within each superpopulation before grouping by constraint. Show the number tested and compare groups with similar diploid sample counts.

- **D. Pathway enrichment among genes with low-diversity coding repeats.** For each callable CDS repeat assigned to one gene, score its CN heterozygosity relative to other CDS repeats with similar motif size, reference tract length, and callable allele count. Take the median locus score per gene and prespecify the cutoff for low diversity before testing pathways. Test human Reactome pathways for overrepresentation, counting each gene once and using all eligible scored genes as the background. Record the Reactome release and gene-ID mapping coverage. Plot observed-to-expected gene count ratios, report observed counts and p-values adjusted across tested pathways, and list the contributing genes so readers can assess overlap among pathways.

## Figure 6. Loci showing departures from Hardy–Weinberg equilibrium

**Plot types.** Use faceted p-value histograms with identical bins (A–B). An optional ternary plot per superpopulation can accompany Table C: place each eligible target CN allele by its zero-, one-, and two-copy genotype proportions, overlay the HWE curve, and highlight significant zero-homozygote candidates from the allele-specific test.

Use the existing locus-wide `hwep` for panels A and B. The script uses a two-sided binomial test of the total homozygote count against expected homozygosity from CN allele frequencies. Validate the calculation and retain full-precision p-values for analysis. Use autosomal loci with complete diploid CN genotypes and calculate the statistic within each superpopulation. Define callability, minimum sample count, and treatment of monomorphic loci in advance.

- **A. HWE by genomic region.** Plot distributions of raw locus-wide p-values for the seven genomic categories in Figure 1B. Label the number of tested loci per group.
- **B. HWE by motif size.** Repeat the plot for motif sizes 1, 2, 3, 4, 5, 6, 7–10, and 11+ bp. Use the same axes, histogram breaks, and superpopulation facets as panel A. Interpret the distributions in light of sample size and the discreteness of the test.

### Companion table C. Exonic repeat alleles with depleted homozygous genotypes

Screen all eligible autosomal exonic target alleles regardless of their locus-wide `hwep`. Define allele-count and genotype-quality criteria before inspecting homozygote counts. Within each superpopulation, tabulate complete diploid individuals carrying zero, one, or two copies of each target nonreference CN allele. For example, for target CN 18, an 18/22 genotype contributes one copy and an 18/18 genotype contributes two.

Use a one-sided exact HWE test for target-homozygote depletion (heterozygote excess). Correct for multiple testing across the prespecified set of eligible allele–population tests, then display candidates with zero observed homozygotes and significant adjusted p-values. Review candidate call rates, depth, and allele balance. Annotate the resulting genes with mouse ortholog and knockout evidence, distinguishing documented embryonic lethality from death of unspecified timing before weaning.

Each row represents one locus, target CN allele, and superpopulation.

| Locus and gene | Repeat allele | Population | Homozygote depletion | Mouse evidence |
| --- | --- | --- | --- | --- |
| Locus ID, gene, exonic region | Motif, reference CN, target CN | Superpopulation, callable diploid count (N), target allele frequency (q) | Observed homozygotes, expected homozygotes (Nq²), adjusted allele-specific p-value | Ortholog, knockout phenotype, source |

## Inputs and decisions before plotting

- Use one GRCh38 annotation release. Define the promoter window relative to the strand-aware transcription start site (1 kb upstream is a candidate). Document how transcript disagreements, overlapping categories, and repeats crossing boundaries are resolved. Verify that every locus counted in Figure 1A receives exactly one category in 1B. An optional all-exon summary can aggregate the exonic categories separately.
- Join VCF sample IDs to superpopulation metadata. Use [statSTR_atarva.py](../downstream/statSTR_atarva.py) with group sample lists, `--sample-prefixes`, `--afreq`, and `--acount` for population allele distributions. Run [cn_lps_stats_atarva.py](../downstream/cn_lps_stats_atarva.py) once per group with `--samples` for group-specific diversity, call rates, and expansion fractions. Join outputs by `locus_id`.
- Define callability and minimum measured allele counts before comparisons. Use the same eligible loci across populations and report group-specific denominators. See the [metric definitions](../downstream/cn_lps_stats_atarva.md) for coverage and missingness.

## Supplementary analyses

- Repeat the diversity plots with `cn_entropy` to examine how rare copy-number alleles contribute to diversity.
- Within a motif-size class, compare canonical motif families across regions at similar reference CN. Group cyclic rotations and reverse complements.
- For repeats fully contained in CDS, estimate the fraction of length-changing alleles whose length difference is divisible by three. Use sequence-resolved REF/ALT lengths and compare with intronic repeats of the same motif size. Di- and tetranucleotide repeats distinguish single-copy changes from changes that preserve the reading frame.
