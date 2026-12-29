# Reproducing the CA1 comparison

The published figures, matrices and TSVs can be used without access to the project. Re-running from source requires the WT SATB2 files and P60 counts. These inputs are kept outside the atlas. Use an empty working directory and copy the Python files in this folder there. Check [input SHA-256 values](../tables/input_hashes.tsv) before running.

## Inputs

1. Set the REFERENCE environment variable to an absolute directory. Place the [archived tables](https://github.com/Ali-Mujahid/satb2_snRNA/tree/e694a736dc20c2123b1cc61dee08546c985009b5/analysis/CA1_H3K27ac_20261229/tables) in its results/tables directory. Required inputs are gene_membership.tsv, gene_signals.tsv.gz, distal_loci.tsv.gz, tracks.tsv, adjusted_comparisons.tsv, direction.tsv, sensitivity.tsv and distal_sensitivity.tsv. The frozen primary models and their sensitivity tests are imported. The workflow retains only CA1 measurements.
2. In the REFERENCE directory create inputs/ with [knownCanonical](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/knownCanonical.txt.gz), [knownIsoforms](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/knownIsoforms.txt.gz) and the four CA1 BigWigs listed in [the track manifest](CA1_tracks.tsv). Preserve the original basenames.
3. Create a separate inputs/ directory next to the scripts. Place [mm10.knownGene.gtf.gz](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/genes/mm10.knownGene.gtf.gz), [mm10-blacklist.v2.bed.gz](https://github.com/Boyle-Lab/Blacklist/blob/master/lists/mm10-blacklist.v2.bed.gz) and [GSE288334_raw_counts.txt.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE288nnn/GSE288334/suppl/GSE288334_raw_counts.txt.gz) in it. The gene-length calculation reads all exons, groups transcripts with knownIsoforms, takes the nonoverlapping union for each canonical gene ID and strips the gene version suffix. Never compute the TPM denominator on the four selected sets.
4. In that same local inputs/ folder provide set_A.bed, set_B.bed, WT_CA1_SATB2.bw and counts_24.tsv, matching the private-source checksums. File A comes from satb2_INVgainpneurons.peaks.bed and B from satb2.CA1_pyramidal.Neurons.narrowPeak. Preserve the original bytes. The sample table is an unfiltered 32,285-gene count matrix with stable IDs in its first column. The workflow selects the 12 WT sublayer columns by name. S and D identify the layers. No RNA differential expression is refitted.

## Execution

Versions used were Python 3.12.14, NumPy 2.5.4, SciPy 1.18.1, pandas 2.3.3, pyBigWig 0.3.30, Matplotlib 3.11.2, statsmodels 0.15.0 and deepTools 3.5.6. Make computeMatrix and plotHeatmap available on PATH. The following commands assume the environment variable REFERENCE is set and Python resolves to the prepared environment.

```bash
set -e
export MPLBACKEND=Agg
python rna.py
python matrix.py
python overlap.py
python models.py
python promoters.py
python heatmap.py
python figures.py
python check.py
```

The scripts create intermediate files in their own directory and results in output/. Start in a fresh directory when changing an input. An existing all.matrix.gz is reused. The two delivered matrices average the three CA1 H3K27ac pools and retain the IgG and WT SATB2 tracks separately. The original component values for each central 500 bp window are in [candidate_windows.tsv.gz](../tables/candidate_windows.tsv.gz).

The filtering code excludes non-primary and blacklisted SATB2 intervals, leaving 33,519 A and 23,500 B rows. The final check independently queries unmerged peak rows for every linked window, validates group and direction totals, examines matrix headers and row counts, verifies RNA denominators and adjusted values, and parses the figure SVGs. Re-rendering may change figure metadata and compressed file checksums.
