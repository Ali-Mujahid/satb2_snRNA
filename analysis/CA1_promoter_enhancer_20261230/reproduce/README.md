# Reproduce the promoter and enhancer comparison

The figures and tables are self-contained. Recomputing them requires the two original WT peak files and the private SATB2 signal track. No raw tracks or peak files are distributed in this folder.

1. Copy the four Python scripts to an empty working directory. Set the DISTAL environment variable to the absolute path of the [earlier analysis](https://github.com/Ali-Mujahid/satb2_snRNA/tree/5e7560cbb26331a18d6cf0be117181dca598dbeb/analysis/CA1_enhancer_SATB2_20261229). This provides checksums.sha256, reproduce/CA1_tracks.tsv and the tables gene_overlap.tsv, candidate_windows.tsv.gz and input_hashes.tsv.
2. Place the [mm10 blacklist v2](https://github.com/Boyle-Lab/Blacklist/blob/master/lists/mm10-blacklist.v2.bed.gz), the four CA1 BigWigs listed in CA1_tracks.tsv and the three project files in inputs/ beside the scripts. Use the filenames in [input_hashes.tsv](../tables/input_hashes.tsv). Keep the original bytes for each file.
3. The run used Python 3.12.14, NumPy 2.5.4, pandas 2.3.3, SciPy 1.18.1, statsmodels 0.15.0, pyBigWig 0.3.30 and Matplotlib 3.11.2. With DISTAL set, run the following commands in sequence.

```bash
set -e
export MPLBACKEND=Agg
python regions.py
python compare.py
python audit.py
python figures.py
```

The workflow creates output/ and an intermediate profiles.npz. The scripts use frozen source hashes and sanity checks for this dataset. Figures include text reporting this frozen comparison. If a source changes, review those checks and annotations before reuse.

## Computation

- regions.py verifies source hashes, checks all 33,523 candidate windows against both WT files, extracts exact CA1 promoter profiles in 50 bp bins and confirms the 4 kb means against the earlier gene table. It masks blacklisted intervals. Its main algorithm merges coverage in each file and intersects the merged intervals. The single IgG control is shared across the three reference H3K27ac pools.
- compare.py constructs mutually exclusive gene lists, compares the full eligible population with restricted subsets and fits gene-level logistic models. The primary models adjust for log transcript length and log RNA abundance. Models involving distal sites additionally account for log₂(1 + number of supported sites) and log₂(1 + mean assigned distance). Sensitivity models also include log₂(1 + signal) for H3K27ac and IgG in the relevant regions. Standard errors are clustered in 1 Mb TSS blocks and use t inference. The 95% confidence intervals are pointwise.
- Each model family uses Benjamini–Hochberg correction across 24 planned tests, covering three site definitions and eight contrasts. Sparse models with fewer than five observations in any contingency cell or fewer than five hits per fitted coefficient are left unestimated and count as P = 1 for multiplicity. Fisher tests are tabulated separately with their own correction. This larger family explains the small difference in distal q values from the original enhancer report.
- audit.py independently rechecks promoter and enhancer overlaps with unmerged, indexed peak rows, checks assignment totals and tests for reuse of the same peak across sites. The combined check is an exploratory sensitivity analysis. At least one enhancer must pass all checks in combination with the promoter.
- figures.py uses 50 bp bins aligned by gene strand. Heatmap ticks use kb. The numbers in matrix column names are bin centres in bp. Purple ticks in the first heatmap flag genes with a distal hit. The paired heatmap displays one enhancer per gene, selected by highest average H3K27ac among qualifying candidates. Its full ±2 kb display includes flanks outside the measured central 500 bp. Locus tracks use 25 bp bins ordered in increasing genomic coordinates and show a qualifying element when available, otherwise the H3K27ac-supported candidate with the highest signal. They are illustrative examples.

## Field guide

- P and E mean promoter and enhancer. A and B label the two WT files. AB_bp counts the bases covered by both files within the specified region. P_total requires a common base in a supported promoter. P_A and P_B count single-file positives, which can overlap. P_A_and_B_anywhere permits disjoint calls within the same promoter.
- E_assigned, E_H3_windows and E_dual_windows count assigned distal elements, H3K27ac-supported ones and qualifying common WT hits per gene. E_elements lists the qualifying IDs. d50_CA1 is mean signal across all assigned sites. S and D identify the RNA sublayers. Neither is the selected non-DE control group.
- Coordinates in tables and [BED6](../BED/) are mm10, zero-based and end-exclusive. The source tss column is the first transcribed base. The anchor for strand + is tss, and for strand − it is tss + 1. Promoters span [anchor − 2000, anchor + 2000). BED strand follows the assigned gene.
- [Heatmap row order](../tables/Promoter_heatmap_order.tsv) · [Promoter matrix](../tables/Promoter_matrix.tsv.gz) · [Displayed distal matrix](../tables/Displayed_distal_matrix.tsv.gz) · [Distal IDs in display order](../tables/Paired_heatmap_order.tsv) · [Locus data](../tables/Track_bins.tsv)
