# SATB2 beyond pyramidal neurons across mammalian brains

[Read the revised manuscript and browse figures](https://ali-mujahid.github.io/satb2_snRNA/mammalian-brain/#manuscript) · [Interpretation and working model](SATB2_findings_and_model.pdf) · [Editable manuscript](SATB2_mammals_revised.docx) · [Figure book](SATB2_revised_figures.pdf)

The revised research manuscript includes 48 references and 11 redesigned figures. [Legends](Legends.md) and [key source tables by figure](Figure_sources.tsv) accompany the PDF, PNG and SVG graphics in figures/. The [findings report](SATB2_findings_and_model.pdf) addresses prior evidence, potential contributions, alternative explanations and the limitations of a proposed model. Its final six pages include the working model, conditional RNA densities and clustered marker heatmap, ATAC tracks, an alternative-promoter analysis and two repeat plates. The comparative analysis covers a targeted selection of public processed measurements. See the [source inventory](../evidence_v1/tables/core_sources.tsv), [assay coverage](../evidence_v1/README.md) and [original comparative release](../v1/README.md).

## Inspect the evidence

Download [supplementary data](SATB2_additional_data.zip) for the TSV tables and notes. The data/ folder provides the marker exclusion, common-class, boundary and promoter-window results separately. Units are recoded within analyses. Do not join numeric donor IDs between independent tables without a documented key. Repeated cells, views, pairwise species comparisons and shared source materials are dependent. The astrocyte screening family has 184 tests. The follow-up window analysis corrects 36 tests separately, with the original definition included as a check. TE sequence overlap, open chromatin, transcription and causal function are distinct endpoints.

Corrections to the earlier evidence report concern the EAE and loop summaries. Twelve of 14 marmoset tissue-by-class comparisons were estimable. The mouse cerebellar wild-type and knockout lists have two and one local records, respectively, and zero promoter matches. The prefrontal primate tests used the paired Wilcoxon procedure. The original source tables retain those values.

## Rechecking results

From a checkout containing manuscript_v2/ and evidence_v1/tables/, run `python3 manuscript_v2/verify_results.py` with NumPy, pandas and SciPy. It verifies selected headline estimates, corrections, denominators and contact totals directly from public tables. [Analysis scripts](Analysis_scripts.zip) include the figure, repeat, contact and window calculations and document builders, with paths relative to the analysis project. Window coefficients are expressed in percentage points. The report's density and track processing details are in cellplates/README.md and the TE definitions in repeat/TE_readme.md in the data ZIP.

The scripts are an audit record. Full regeneration also requires the processed atlas files, annotations, earlier project extracts and intermediate matrices in the indicated directories. These are not all redistributed in the code ZIP. See the source manifest and the original repositories for terms of use. No new sequencing reads were processed. The manuscript awaits author and institutional declarations.
