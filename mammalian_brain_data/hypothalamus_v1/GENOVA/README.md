# Mouse hypothalamus and chromosome contacts

Read GENOVA_report.pdf alongside Supplementary Fig. S17 of the mammalian manuscript. G1 and G2 are also supplied as separate vector and raster files. All input measurements are processed. No alignment, raw sequencing data or synthetic contacts were used.

## Data

* [Liu et al. 2023](https://doi.org/10.1038/s41586-023-06805-y) report the source study. [NeMO processed 100 kb matrices](https://data.nemoarchive.org/biccn/grant/u19_cemba/ecker/epigenome/cellgroup/m3C-seq/mouse/processed/counts/Raw.100K.tar.gz) are weighted methyl-3C summaries. The word Raw in the archive name refers to processed matrices before further transformations.
* [Supplementary Table 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC10719113.1/41586_2023_6805_MOESM6_ESM.csv) provides nuclear long-range cis and trans counts. The two HY dissection codes include four sample labels. The pooled subclass matrices can include other dissections. No RNA cell has been joined to a 3C cell. The PVR matrix label was not assigned to a differently named nuclear subclass.
* [GSE246791](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246791) provides positive co-accessibility predictions. See tables/links_3d.tsv in the atlas for the source link intervals. The four partner bins shared by 20 resolved predictions are fixed here. Each represents one distinct genomic bin.
* [GENOVA](https://doi.org/10.1093/nargab/lqab040) version 1.0.1. The source labels, chromosome 1 hashes of origin (whole member SHA-256), common bin coverage and independent Python centre calculations are recorded in coverage.tsv.

## Tables and checks

All genomic coordinates use mm10. Bin numbers are zero-based, and intervals are half-open. The ATA flag in domains.tsv indicates which 83 of 152 candidate reference domains had adequate size and flanks. anchors.tsv, anchor_values.tsv and aggregates.tsv give the reference screen, individual weights and GENOVA signals. Rows and columns correspond to the displayed image from top left. The central box in the aggregate TAD panel spans the middle half on each axis. APA windows run from negative to positive offset along columns, with GENOVA's reversed row order. Centre values agreed with direct extraction to 1e-6.

The domain_pairs table contains GENOVA intra_inter_TAD sums of distance-normalised values for each domain and consecutive retained domain IDs. They depend on size and the package's indexing convention. Use matched.tsv for the primary comparison. It counts every assigned within-domain or between-domain pair, including implicit zeroes, by distance. The numerator and denominator are means of the original weights for each set. The nine ratios receive equal weight in summary.tsv. decay.tsv covers 100 kb to 20 Mb. No ratio is a p-value. Leave-one-bin-out ranges describe sensitivity, not confidence intervals.

The storage table audits all records in two complete pooled files, with no stored trans pixels. This is a property of the export. For actual genome-wide measurements see nuclei.tsv and cis_trans.tsv. Restrict region to HY and subclass to All for the overall estimate. Other rows overlap. The denominator for trans percentages is long-range cis plus trans. Cis separations are greater than 2,500 bp. These data cannot identify a trans partner.

## Reproduction

Unzip GENOVA.zip into an empty working directory. To redraw both plates from the included tables run the last command alone. To regenerate the numerical analyses first save both linked source files locally. Python packages include numpy, scipy, matplotlib, pandas and h5py. R requires GENOVA and data.table. The archive input is about 10 GB. Extraction stops after finding the required eight members and verifies each hash.

```sh
python3 hypothalamus/edition/code/collect.py Raw.100K.tar.gz 41586_2023_6805_MOESM6_ESM.csv
python3 hypothalamus/edition/code/anchors.py
Rscript --vanilla hypothalamus/edition/code/aggregate.R
python3 hypothalamus/edition/code/summary3c.py
python3 hypothalamus/edition/code/plates3c.py
```

