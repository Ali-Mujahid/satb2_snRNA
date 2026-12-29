# Reproduce the reference analysis

Run in a fresh copy of this directory alongside the supplied tables directory. Python and deepTools versions appear in [environment.txt](../tables/environment.txt). The executed deepTools package was 3.5.6. On this Mac the deeptoolsintervals extension was built using dynamic Python symbol resolution to avoid loading a second Python interpreter. No analysis logic was modified.

1. For a replay from the exported results run `python3 replay.py` once. It reconstructs the minimal gene lists and RNA columns from the adjacent membership table, using the exported precision. This replay reproduces the BEDs. Alternatively place the four original files, full CA1_sublayers_cKO_vs_WT.txt and the saved paired DESeq2 interaction_full.tsv in inputs and skip replay.py. Checksums in [input_checksums.tsv](../tables/input_checksums.tsv) refer to the original files. The saved interaction is the added genotype term in a mouse + sublayer + superficial×cKO model, fitted with the earlier paired P60 counts. This project does not refit RNA.
2. Place the [mm10 knownGene GTF](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/genes/mm10.knownGene.gtf.gz), [mm10 blacklist v2](https://github.com/Boyle-Lab/Blacklist/blob/master/lists/mm10-blacklist.v2.bed.gz), [knownCanonical](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/knownCanonical.txt.gz), [knownIsoforms](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/knownIsoforms.txt.gz), [kgXref](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/kgXref.txt.gz) and [Registry v3 mm10-cCREs.bed](https://downloads.wenglab.org/Registry-V3/mm10-cCREs.bed) in inputs. The GTF supplies all coordinates, knownCanonical selects transcripts and knownIsoforms groups transcripts for the alternative span BEDs. Versions of UCSC files can vary. Check the original hashes.
3. Download each of the nine public BigWigs listed in [source_urls.txt](inputs/source_urls.txt) to inputs, retaining its original name. [tracks.tsv](../tables/tracks.tsv) contains sizes and hashes. The raw reference tracks are separate from this result package.
4. Run the following in order with computeMatrix and plotHeatmap on PATH.

```bash
python3 prepare.py
python3 matrices.py
python3 signals.py
python3 statistics_ca1.py
python3 specificity.py
python3 figures.py
python3 audit.py
```

All derived files are written to a new results subdirectory and intermediate caches to the script directory. Start with a clean copy if changing the input data. The scripts use pickles only for intermediate files that they create locally. The model scripts expect this specific cohort and these specific input definitions. Figure captions incorporate numbers for this run and require review for any new cohort.

## Reading the files

- The [BED audit](../tables/BED_checks.tsv) lists all 6-column files. BED6/as_supplied gives requested input memberships, BED6/*.bed the analysis groups and filtered plotting coordinates, and BED6/gene_spans the outer boundaries of all annotated transcripts by gene. BED6/distal contains 500 bp windows. Distal strand indicates the assigned gene's transcriptional orientation for plotting. It does not specify enhancer orientation.
- The [deepTools code](matrices.py) runs computeMatrix reference-point TSS, reference-point center and scale-regions with all three CA1 pools as separate samples. It then runs plotHeatmap, with bilinear display interpolation and common colour limits. The sorted BEDs under deepTools preserve native deepTools output columns. Use the BED6 directory for six-column files.
- The [per-gene table](../tables/CA1_per_gene.txt) has one line per stable ID. Here n50 = 0 leaves d50_CA1 unavailable. A missing body signal can also reflect an overlapping blacklist region within the gene or 3 kb flanks. The distal loci table includes assignments to 100 kb. Filter distance ≤ 50,000 bp to reconstruct the primary result. For strict sensitivity analysis both RNA fits must have padj and comparison IDs must occur in both rows of the supplied list. The separate stable_control sensitivity defines controls by both absolute RNA log₂ fold changes below 0.2.
- [Additional distal tests](specificity.py) compare the centre to two equal-width windows centred ±1.5 kb from each candidate. Both flanks must avoid all cCREs, annotated promoters and blacklisted intervals. The analysis averages within genes and compares log₂[(1 + centre)/(1 + flanks)]. Covariates include the full candidate count and distance. [Primary statistics](statistics_ca1.py) use A minus B. The direction table uses up minus down, while the additional distal sensitivity table explicitly uses down minus up. Regional ranks are computed separately for each reference population on the same eligible genes.
- Column p in adjusted tables is the model P value. BH_q adjusts within each table. MW_p and Spearman_p are unadjusted tests. Spearman_BH_q corrects the raw Spearman family. In correlations the partial_rho uses residualised ranks and p tests the ranked predictor with block-clustered standard errors. All samples, including IgG, are reference samples. The displayed per-gene estimates are not per-mouse chromatin results.
