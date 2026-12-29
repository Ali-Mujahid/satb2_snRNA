# H3K27ac near CA1 response genes and overlap with WT SATB2

[Ten-page report](CA1_enhancers_and_SATB2.pdf) · [Editable figures](figures/) · [78 DEG candidates](tables/DEGs_both_peaks_at_H3K27ac.tsv) · [142 associated windows](tables/DEG_joint_windows.tsv) · [All genes](tables/gene_overlap.tsv) · [Methods and scripts](reproduce/)

**Main finding.** In an independent mouse CA1 reference, distal elements near superficial-only and shared response genes have modestly higher H3K27ac than those near non-DE genes. Deep-only genes have a similar estimated increase with greater uncertainty. The results point to acetylated neighbourhoods around part of the RNA response. Across the gene set as a whole, the two WT SATB2 files support a similar fraction of DEGs and non-DE genes.

![Distal H3K27ac by gene set, with one CA1 IgG control](figures/01_Distal_box_and_profile.png)

## How to read the comparison

The P60 RNA groups use the early Satb2 cKO versus WT comparisons. Superficial comprises C2+C3 and deep comprises C1+C5. C8 is excluded. We retained the [original group definitions and mm10 coordinates](https://github.com/Ali-Mujahid/satb2_snRNA/tree/e694a736dc20c2123b1cc61dee08546c985009b5/analysis/CA1_H3K27ac_20261229). A gene called in one layer only passed the adjusted P < 0.05 threshold in that comparison alone. Opposite-layer adjusted P was unavailable for 97 superficial-only and 12 deep-only IDs. A genotype-by-sublayer test is needed for evidence of differential effects. The supplied non-DE file contained 7,738 unique IDs, of which 838 were significant in the other sublayer. The 6,900 controls have adjusted P ≥ 0.05 in both fits. They represent a selected subset of tested genes.

The [reference study, Fig. 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12589488/) profiled sorted CA1 pyramidal nuclei pooled across the sublayers. These animals were female and approximately P105 after 12 weeks of housing from weaning. We used the three standard-cage CA1 H3K27ac tracks GSM8765511–13 and **one CA1 IgG** control, GSM8765526, from [GSE288333](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288333). The same reference signal is queried at different genes. A difference between gene sets cannot establish that acetylation changes in the cKO or that the two sublayers have different H3K27ac levels.

### Why does the deep-only group miss the significance cutoff?

| P60 RNA group | All genes | With an assigned element | Median RPKM | Adjusted difference vs non-DE, 95% CI | BH q |
|---|---:|---:|---:|---:|---:|
| Superficial only | 1,201 | 826 | 7.24 | +0.156 [0.094, 0.218] | 0.0000164 |
| Deep only | 168 | 108 | 8.00 | +0.161 [0.006, 0.315] | 0.133 |
| Shared | 574 | 400 | 7.06 | +0.140 [0.051, 0.230] | 0.0122 |
| Non-DE | 6,900 | 4,253 | 6.48 | Reference | — |

The deep-only median is the highest. The model estimate almost matches the superficial-only estimate, but comes from 108 genes compared with 826. Its unadjusted P of 0.041 becomes 0.133 after multiple testing. The direct superficial-only minus deep-only contrast is −0.023 [−0.180, +0.133], q = 0.822. We find no convincing difference between the two estimates. Equivalence remains untested.

The medians describe untransformed per-gene signal. Model differences are on the log₂(1 + RPKM) scale. Models adjust for RNA abundance and transcript length, plus element count and distance for distal sites. Standard errors allow for clustering within 1 Mb genomic blocks. Intervals are pointwise. Benjamini–Hochberg correction covers the 18 primary comparisons. Genes provide observations for this association analysis. The model cannot estimate biological variability in cKO versus WT H3K27ac. [Effect estimates](figures/02_Distal_and_promoter_effects.svg) · [Model table](tables/reference_models.tsv) · [Sensitivity analyses](tables/reference_sensitivity.tsv)

### Where is the signal strongest?

Shared DEGs show higher H3K27ac over the full ±2 kb promoter window, with a median of **11.66 vs 9.86 RPKM** for 569 shared and 6,696 non-DE genes (q = 0.0000428). The strand-aligned profile reveals a broader distribution around the start site. In an exploratory split into three intervals, shared genes have lower signal in the central ±250 bp (15.98 vs 19.69, q = 0.000140) and higher signal 250–2,000 bp downstream (11.96 vs 8.64, q = 5.58 × 10⁻¹²). This downstream segment may include transcribed sequence. Nine segment contrasts form a separate correction family. [Promoter figure](figures/02b_Promoter_shape.svg) · [Segment statistics](tables/promoter_segments.tsv)

[H3K27ac marks many active enhancers](https://pmc.ncbi.nlm.nih.gov/articles/PMC3003124/) and is also present at active promoters. The histone modification is widely conserved. Which sites carry it can vary with cell identity, age and physiological state. A marked site alone cannot establish enhancer function, target identity or direct regulation by SATB2. Broad transcriptional activity around a gene is a plausible contributor to this pattern.

Two checks narrow that interpretation. After adding promoter and IgG signal to the model, superficial-only genes retain higher distal signal (q = 0.00414) and the shared-gene association weakens (q = 0.123). Comparing the candidate centre with nearby flanks 1.5 kb away gives q = 0.123, 0.160 and 0.178 for superficial-only, deep-only and shared genes, respectively. The evidence is stronger for the broader neighbourhood than for selective enrichment at the precise centre. [Local controls](tables/local_control_tests.tsv)

### Does the RNA direction matter?

| RNA group | Up in cKO, measured genes | Median RPKM | Down in cKO, measured genes | Median RPKM | Up vs down q |
|---|---:|---:|---:|---:|---:|
| Superficial only | 459 | 7.01 | 367 | 7.45 | 0.318 |
| Deep only | 53 | 7.22 | 55 | 8.34 | 0.352 |
| Shared | 187 | 6.19 | 213 | 8.20 | 0.00703 |

Among the 574 shared genes, 273 increase in both layers, 300 decrease in both and *Grid2* changes in opposite directions. *Grid2* has no assigned distal candidate and is kept separate. The stronger distal signal near shared downregulated genes is sensitive to additional promoter and IgG adjustment (q = 0.130). RNA direction refers to the cKO/WT comparison. The reference acetylation data cannot identify activation or repression by SATB2. [Direction plots](figures/03_Direction_box_and_profiles.svg) · [Model results](tables/direction_models.tsv)

### Are the non-DE controls active or silent?

The [companion CA1 nuclear RNA dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288334) provides an independent estimate of abundance. We used NC1_CA1, NC2_CA1 and NC3_CA1 as the standard-housing columns, interpreting NC as the normal condition. Gene-level TPM is estimated from counts per kb of union exonic length in mm10.knownGene.gtf, normalised per library over all length-matched genes and averaged across three pools. Of 55,487 reference IDs, 55,406 had lengths. These estimates depend on gene models and do not resolve isoforms.

| Non-DE reference class | Genes | Genes with distal measurements | Median distal RPKM | Median promoter RPKM |
|---|---:|---:|---:|---:|
| Above 5 TPM | 5,943 | 3,763 | 6.49 | 10.01 |
| Below 5 TPM | 953 | 489 | 6.46 | 8.81 |
| Unmatched | 4 | 1 | — | — |

No mean equals 5. The two measured groups differ at promoters (q = 2.16 × 10⁻¹⁹), with limited evidence of a distal difference (q = 0.115). In the P60 data all 6,900 controls have detectable counts in each of six WT mouse pseudobulks in **both** layers. Below 5 TPM is a low-expression category. The evidence does not establish silence.

The independent RNA reference and the P60 3′ nuclear UMIs have different measurement scales. The P60 table includes UMIs per million and a separate length-adjusted proxy. The proxy places 20 genes below 5. It is an exploratory sensitivity check because 3′ UMI recovery differs from whole-transcript counting. [Expression distributions](figures/04_NonDE_expression.svg) · [Non-DE values](tables/NonDE_expression.tsv) · [Library checks](tables/RNA_QC.tsv)

Among genes above 5 reference TPM, the adjusted distal differences from non-DE are +0.213 for superficial-only and +0.215 for shared genes. Tests of how those contrasts vary between high and low RNA strata give q = 0.0109 and 0.00519, respectively. The corresponding deep-only test gives q = 0.718. This exploratory comparison concerns expression strata, distinct from a genotype-by-sublayer interaction. [Expression-matched comparisons](figures/05_Expression_context.svg) · [Tests](tables/expression_interactions.tsv)

## Which DEGs have both WT SATB2 peak calls inside an acetylated candidate window?

**78 genes** have support at 142 windows. Up and down count distinct gene IDs once per row. The denominator for the last column is the number of genes with at least one H3K27ac-supported candidate window.

| Gene list | Up | Down | Both directions combined | Genes with H3K27ac support | Fraction with both calls |
|---|---:|---:|---:|---:|---:|
| [Superficial only](tables/Superficial_only_WT_both.tsv) | 24 | 19 | 43 | 768 | 5.6% |
| [Deep only](tables/Deep_only_WT_both.tsv) | 5 | 5 | 10 | 102 | 9.8% |
| [Shared](tables/Shared_WT_both.tsv) | 9 | 16 | 25 | 379 | 6.6% |
| All DEGs | 38 | 40 | 78 | 1,249 | 6.2% |
| Non-DE | — | — | 269 | 3,873 | 6.9% |

The two-file overlap rate is similar after adjusting for gene length, RNA abundance, number of supported windows and distance (odds ratio 1.00, 95% CI 0.75–1.33, q = 0.997). The logistic regressions use 1 Mb blocks and correct 15 comparisons per overlap definition. The 78 candidates represent 4.0% of all 1,943 DEGs, including genes without assigned elements. The overlap helps prioritise loci. It gives little evidence of a global excess of WT SATB2 binding among these DEGs. [Plot](figures/06_Overlap.svg) · [Full counts by direction and file](tables/overlap_counts.tsv) · [Odds ratios](tables/SATB2_odds.tsv)

### How a window qualifies

1. We kept the original 33,523 [ENCODE Registry v3 mouse distal enhancer-like elements](https://downloads.wenglab.org/Registry-V3/mm10-cCREs.bed) linked to 5,587 genes. Windows are 500 bp centred on each element, excluding mm10 blacklist and ±2 kb of any annotated transcript start. We assigned each midpoint to the nearest untied canonical transcription start site genome-wide within 50 kb. BED6 strand follows the assigned gene. Proximity is a hypothesis about the target.
2. **All assigned candidates** enter the initial boxplots regardless of their signal. We average the three CA1 tracks, average windows per gene and give each measured gene equal weight. Unassigned genes have missing signal. For the peak-overlap analysis only, a supported window has mean H3K27ac above the single IgG control and at least two of three pools above that control. This operational filter is separate from statistical peak calling.
3. File A is satb2_INVgainpneurons.peaks.bed. File B is satb2.CA1_pyramidal.Neurons.narrowPeak. We used checksum-verified local copies of the LiSC sources, with 34,292 and 23,868 input rows, respectively. Both were identified as WT by the project. File A may combine source lists, so agreement is counted as support from two files. Independence of the calls remains unverified. The CA1 SATB2 signal track matches the mm10 chromosome sizes. The BED files are interpreted as mm10 subject to confirmation of their original alignment metadata.
4. After removing blacklisted peaks, A and B must share at least one base **inside the same supported window**. The stricter requirement of at least 50 shared bases retains 76 genes. Restricting peak overlap to the original element boundaries retains 72. Requiring (1 + H3K27ac)/(1 + IgG) ≥ 2 retains 71. Each check is separate. Omitting the H3K27ac filter gives 86 genes. The assays come from different material, so overlap cannot establish simultaneous binding in a nucleus.

[Heatmaps of the 142 DEG-linked windows](figures/07_Same_window_heatmaps.png) · [Ptn, Ptprg and Cntn3](figures/08_Loci.svg) · [Nr4a1, Npas2 and Id2](figures/09_Loci.svg) · [Per-window values](tables/DEG_joint_windows.tsv)

### Data guide

- [BED6 windows](BED/) and [processed deepTools matrices and heatmaps](deepTools/) use the same gene sets. The full matrix has 33,523 windows and the filtered matrix has 587, including 445 non-DE windows. Each row represents an element. The heatmaps include one CA1 IgG and one WT SATB2 coverage track in its native units. The SATB2 track's normalisation and correspondence to a particular peak file remain unverified. Avoid comparing its amplitude to the H3K27ac scale.
- [All windows](tables/candidate_windows.tsv.gz) use zero-based, end-exclusive start and end for the 500 bp window and left and right for the native interval. AB_bp counts common peak bases within the window. In the [gene table](tables/gene_overlap.tsv), assigned, H3_support and H3_AB count windows for each gene. S and D identify the superficial and deep fits. Neither denotes non-DE.
- [Profiles](tables/profiles.tsv) and [promoter profiles](tables/promoter_profiles.tsv) are aligned by gene strand. deepTools computeMatrix used ±2 kb at 50 bp resolution for elements. Blacklisted flank bins were masked. Pooled means in the figures differ from the medians in the boxplots. Editable SVGs retain text, with dense heatmap grids rasterised where applicable.
- [Input checksums](tables/input_hashes.tsv) · [Reproduction guide](reproduce/) · [Output checksums](checksums.sha256)

**Next test.** Compare H3K27ac in matched WT and cKO sublayers, starting at *Ptn*, *Ptprg* and *Cntn3*. A genotype-by-sublayer contrast would test whether acetylation changes differ by layer. Chromatin contact data can help link elements to promoters. Perturbing an individual element would test whether it contributes to the RNA response.
