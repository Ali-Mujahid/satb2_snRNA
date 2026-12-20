# CA1 proposal

[Open the interactive atlas](https://ali-mujahid.github.io/satb2_snRNA/CA1-proposal/) · [Offline viewer](https://github.com/Ali-Mujahid/satb2_snRNA/raw/refs/heads/main/CA1-proposal/downloads/Offline.zip) · [Donor-level results](data/donor_genes.tsv) · [Sensitivity analysis](data/sensitivity.tsv)

Extract the offline ZIP and open CA1-proposal.html in a modern browser. All 12 interactive figures, the expression matrices used by the viewer and the plotted data are embedded. The larger analysis archives and links to the original studies need a connection.

## What was measured

| WT source | Sections | Age | Orientation |
| --- | ---: | --- | --- |
| Zhuang-ABCA-1 | 6 | P56–62 | coronal |
| Zhuang-ABCA-2 | 6 | P56–62 | coronal |
| Zhuang-ABCA-3 | 7 | P56–62 | sagittal |
| Allen 638850 | 6 | P56 | coronal |

The 9,231 retained cells are from dorsal CCF CA1 in subclass 016 CA1-ProS Glut. The fourth Zhuang donor contributed no cells in the selected window. Use **P56 · 638850 only** to keep the strict P50–60 age criterion. The three other brains have a study age range that crosses the cutoff. The 13 additional Allen P56 ISH experiments (11 targets) have whole-CA1 summary measurements only. They are separate from the MERFISH comparisons.

The same three markers (*St18*, *Ndst4*, *Col11a1*) have higher mean expression on the deep side in all four MERFISH donors. *Calb1* favours the superficial side. The three donors that measure *Satb2* show a superficial bias in the primary window. WT1 reverses under a strict CA1sp mask. Neither *Ptn* nor *Grid2* was assayed in these MERFISH panels. Examine their ISH images separately.

Depth is estimated from within-section ranks of residuals from local quadratic fits (61 cells). Deep and superficial correspond to the outer thirds. The middle third remains visible. Every depth assignment is independent of the marker expression being plotted. Physical maps keep x and y at the same scale. The expanded maps help visualise depth and cannot be used to measure distances. See the table of window and mask checks above.

Each donor’s expression contrast averages the superficial minus deep differences across sections after ln(1 + 1,000 × counts / panel total). The optional two-sided sign test uses one nonzero contrast per donor. At most four brains contribute, so the smallest attainable two-sided P is 0.125. The spatial results describe WT anatomy. A causal effect of the knockout cannot be inferred from these atlases.

## P60 study

The mouse-paired analysis uses C2+C3 and C1+C5 from six WT and six cKO mice. C8 is excluded. Each gene had at least ten counts in at least six mice per layer for the paired fit. DESeq2 used mouse, layer and a superficial cKO indicator, with poscounts size factors and no independent filtering. The interaction estimates differences in log2 fold changes between layers. The shared sequencing partition and limma checks reuse mice. The 247 primary interactions at BH q < 0.05 include 145 passing the subset check, of which 136 also pass the limma check. The separate frozen contrasts give 574 genes significant in both pools, 573 changing in the same direction. See [the original fit definitions](../analysis/ca1_layer_volcano_20261127/PROVENANCE.json).

## Files and reproducibility

* [Tables](downloads/Tables.zip) contains count matrices, fitted models, metadata, spatial contrasts and section data. [AnnData](downloads/AnnData.zip) contains the original coronal pair and the two additional embeddings. The 10 original [figures](downloads/SVGs.zip) and [report](downloads/Original_report.zip) predate the expanded comparison.
* Source metadata, retrieval code and statistical scripts are in [src](src). Some original scripts use local project archives. The published results and count tables support independent checks. The Allen 638850 source was read by byte ranges. Selected cell labels, section IDs, gene order, sparsity and integer counts were checked. No whole-file digest is claimed for this remote matrix.
* The Pages entry point in [site](../site/CA1-proposal/) verifies a pinned SHA-256 digest before inflating atlas.bin. To rebuild after UI changes, extract the viewer JSON after the script prefix `const D=` in the offline HTML into viewer.json, or run pack.py with the original analysis directory. Run `python3 src/build.py /path/to/expanded` from this folder. The builder reads viewer.json and the repository’s fflate vendor files.
* SVG downloads keep text, paths and individual dots editable. The current view and all-view ZIP export use the active settings. Spatial sublayer colour values, significance annotations and test choice can be inspected with the figure data.

## Source credit

[Zhang et al., Nature 2023](https://www.nature.com/articles/s41586-023-06808-9) and the [Allen ABC Atlas](https://alleninstitute.github.io/abc_atlas_access/notebooks/zhuang_merfish_tutorial.html) provided the three Zhuang datasets. [Zeng, Allen Institute, 2023, MERSCOPE v1 638850](https://api.brainimagelibrary.org/web/view?bildid=ace-den-fix) is distributed under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The data here are filtered and transformed for noncommercial research. See also the [Allen Mouse Brain Atlas ISH documentation](https://brain-map.org/support/documentation/in-situ-hybridization-ish-data) and [Pachicano et al., Nature Communications](https://www.nature.com/articles/s41467-025-66613-y). Their Figure 4 and Supplementary Figure 5 source files differ for *Lrmp* and *Peg10*. The viewer uses the supplementary headers and flags the uncertainty. Original data rights remain with their providers.
