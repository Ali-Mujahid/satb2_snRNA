# WT SATB2 at H3K27ac-supported CA1 promoters and distal elements

[Five-page figure report](CA1_promoters_and_enhancers.pdf) · [Summary counts](tables/Summary.tsv) · [All 1,943 DEGs](tables/All_DEGs.tsv) · [Editable figures](figures/) · [Methods and scripts](reproduce/)

**614 DEGs have promoter support and 78 have distal support. Twenty-nine occur in both lists.** This yields 663 unique genes. Among H3K27ac-supported promoters, common WT SATB2 peaks occur less frequently in DEGs than in the selected non-DE controls. The number of promoter hits alone does not demonstrate enrichment.

![CA1 stacked bars by RNA response direction](figures/Directional_bars.png)

## Counts by gene and cKO RNA direction

We grouped the frozen P60 early cKO versus WT fits by significance in superficial CA1 (C2+C3) and deep CA1 (C1+C5), excluding C8. “Only” in an RNA group indicates significance in one saved fit. It does not establish a genotype-by-sublayer interaction. Each row counts distinct stable gene IDs. The two total columns both include the genes in the last column.

| RNA group | Direction | Eligible | Promoter total | Distal total | Promoter only | Enhancer only | Both |
|---|---|---:|---:|---:|---:|---:|---:|
| Superficial only | Up | 653 | 194 | 24 | 188 | 18 | 6 |
| Superficial only | Down | 530 | 177 | 19 | 170 | 12 | 7 |
| Deep only | Up | 82 | 28 | 5 | 25 | 2 | 3 |
| Deep only | Down | 79 | 24 | 5 | 22 | 3 | 2 |
| Shared | Up | 271 | 102 | 9 | 96 | 3 | 6 |
| Shared | Down | 297 | 88 | 16 | 83 | 11 | 5 |
| Shared | Opposite | 1 | 1 | 0 | 1 | 0 | 0 |
| **All DEGs** | **Up** | **1,006** | **324** | **38** | **309** | **23** | **15** |
| **All DEGs** | **Down** | **906** | **289** | **40** | **275** | **26** | **14** |
| **All DEGs** | **All** | **1,913** | **614** | **78** | **585** | **49** | **29** |

*Grid2* increased in superficial CA1 and decreased in deep CA1. Its promoter qualifies, so it contributes once to the total and is excluded from up/down comparisons. The [30 excluded DEGs](tables/Excluded.tsv) include 29 with a blacklisted promoter and one non-primary locus. Among 1,913 eligible genes, 1,250 have [no qualifying common peak](tables/No_joint_hit.tsv). Missing or unassigned elements can contribute to this category.

- [585 promoter-only genes](tables/Promoter_only.tsv) · [49 enhancer-only genes](tables/Enhancer_only.tsv) · [29 genes with both, including sensitivity checks](tables/Both_checked.tsv)
- [614 promoter hits](tables/All_promoter_hits.tsv) · [78 enhancer hits](tables/All_enhancer_hits.tsv) · [All gene sets including non-DE](tables/All_genes.tsv.gz)
- [Promoter heatmaps](figures/03_Promoter_heatmaps.png) · [Paired promoter and enhancer heatmaps](figures/04_Paired_regions.png) · [Example loci](figures/05_Example_tracks.svg)

### Which comparisons are most informative?

“Promoter only” means that only the promoter met the joint criteria among the regions assessed. Of 585 such genes, **211 have no assigned distal element** within 50 kb. Another 19 have distal candidates below the H3K27ac filter. The remaining 355 have an H3K27ac-supported element without a common peak. Three enhancer-only genes lack promoter H3K27ac support. Promoter and distal windows also differ in width, and genes can have several distal candidates.

Among [1,149 DEGs with H3K27ac support in both region types](tables/Counts_both_H3.tsv), 355 are promoter only, 46 enhancer only, 29 both and 719 neither. There are 183, 21 and 15 upregulated genes and 172, 25 and 14 downregulated genes, respectively, in those three positive categories. The [assigned-element analysis](tables/Counts_assigned.tsv) includes any gene with a retained candidate, regardless of signal.

### Does the DEG list have more SATB2 overlap?

| Region assessed | DEGs with a hit | Non-DE with a hit | Adjusted odds ratio, 95% CI | BH q |
|---|---:|---:|---:|---:|
| H3K27ac-supported promoter | 614/1,734 (35.4%) | 2,960/6,412 (46.2%) | 0.69 [0.61, 0.78] | 7.56 × 10⁻⁸ |
| H3K27ac-supported distal element | 78/1,249 (6.2%) | 269/3,873 (6.9%) | 1.00 [0.75, 1.33] | 1.00 |
| Both regions supported by H3K27ac | 29/1,149 (2.5%) | 150/3,725 (4.0%) | 0.68 [0.45, 1.04] | 0.257 |

The earlier comparison measured **how much H3K27ac** was present. This comparison asks **how often two SATB2 peak calls coincide** in a region passing the H3K27ac filter. Higher average acetylation near shared response genes can coexist with fewer promoter peak overlaps. The current analysis cannot explain why those overlap rates differ or show how SATB2 loss changes the mark.

The combined down-versus-up promoter comparison gives a conditional odds ratio of 1.10 [0.89, 1.37], q = 0.793. We found no clear directional bias. Neither distal nor joint promoter–distal overlap differed convincingly by RNA direction. The non-DE controls are a selected subset from the supplied lists. These associations need not generalise to every expressed gene.

[Odds-ratio plot](figures/02_Background_comparison.svg) · [Models and unadjusted contingency tests](tables/Association_tests.tsv)

## Which regions qualified?

The project identified both SATB2 files as WT. A is satb2_INVgainpneurons.peaks.bed. B is satb2.CA1_pyramidal.Neurons.narrowPeak. We verified local copies against the [previously archived checksums](https://github.com/Ali-Mujahid/satb2_snRNA/blob/5e7560cbb26331a18d6cf0be117181dca598dbeb/analysis/CA1_enhancer_SATB2_20261229/tables/input_hashes.tsv). File A may combine source lists. Agreement therefore means two-file support, with independence unresolved. We retained the original mm10 interpretation. The signal track has matching chromosome sizes, but the peak files lack independent build metadata.

1. The primary promoter is the canonical mm10.knownGene transcript start ±2 kb, a 4,000 bp interval. Distal regions are the [same 33,523 candidate windows](https://github.com/Ali-Mujahid/satb2_snRNA/tree/5e7560cbb26331a18d6cf0be117181dca598dbeb/analysis/CA1_enhancer_SATB2_20261229) as before, 500 bp centred on ENCODE mouse distal enhancer-like elements, outside annotated TSS exclusion zones and assigned to the nearest untied canonical TSS within 50 kb.
2. In each region, mean CA1 H3K27ac and at least two of three individual reference pools must exceed one CA1 IgG track. These are published standard-housing [GSE288333](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288333) RPKM tracks GSM8765511–13 and GSM8765526 from [Fuentes-Ramos et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12589488/). These independent samples pool the CA1 sublayers and do not provide matched cKO measurements. This threshold is an operational screen.
3. At least one base in the region must be covered by both A and B after blacklist filtering. Among the 1,734 H3K27ac-supported DEG promoters, A overlaps 880 and B overlaps 741. Both appear somewhere in 630 promoters, but 16 have spatially separate calls. The remaining 614 meet the common-base definition.
4. Promoter and enhancer hits are combined by stable gene ID. Distal assignment uses proximity. Overlap cannot demonstrate direct gene regulation, enhancer–promoter contact or binding in the same nucleus. The WT SATB2 coverage track is shown in native units for context only. Its exact normalisation and correspondence to a peak file remain unconfirmed.

## Sensitivity checks

- Requiring local H3K27ac support within 500 bp around a shared promoter segment retains **599/614** promoter hits and all 29 genes with hits in both regions. Windows near promoter boundaries are shifted to stay within ±2 kb. Requiring at least 50 cumulative common peak bases retains 609 promoter hits.
- **28/29** genes have a promoter and at least one distal element supported by distinct peak intervals in each file. *Gse1* reuses a peak across the two windows. For 22 genes a qualifying distal element lies at least 5 kb from the TSS, and for 18 at least 10 kb away.
- [23 candidates](tables/Both_stricter_checks.tsv) pass a combined exploratory screen, 12 up and 11 down. We require local promoter support, (1 + H3K27ac)/(1 + IgG) ≥ 2 and ≥50 common peak bases in each of the two regions, an overlap within the original distal element and its 500 bp window, and no reuse of a contributing peak across the two regions. These thresholds prioritise follow-up and do not validate direct targets.
- [Full counts](tables/Counts_eligible.tsv) · [58 distal windows linked to the 29 genes](tables/Both_site_checks.tsv) · [Promoter overlap segments](tables/DEG_promoter_segments.tsv) · [Promoter measurements](tables/promoters.tsv.gz)

### Examples

*App* has promoter support and two H3K27ac-supported candidate distal elements lacking common WT calls. *Ptn* has two distal hits and a promoter hit in file A alone. *Alcam* has support at its promoter and a candidate approximately 25.3 kb away. *Nrxn1* and *Nlgn1* have promoter hits but no assigned distal candidate in this analysis. Their distal regulation remains unassessed.

![Promoter and distal coverage for App, Ptn and Alcam](figures/05_Example_tracks.png)

[Figures](figures/) · [BED6](BED/) · [Tables](tables/) · [Reproduction guide](reproduce/) · [Checksums](checksums.sha256)
