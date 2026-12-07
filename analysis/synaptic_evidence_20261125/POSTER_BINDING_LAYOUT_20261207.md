# Poster binding heatmap and dotplot

The poster layout is a redesign of the existing compact audit: 600 × 552 CSS px with role labels, or 600 × 520 without them, at the default 13 px type size (34.7% or 32.7% of the previous 1120 × 852 area). Width and row-height controls do not scale text; minimum widths expand as necessary for larger type or numerical labels.

Four RNA columns retain superficial CA1 C2+C3, deep CA1 C1+C5, inhibitory C1, and the original parent inhibitory C6. C8 is excluded from superficial; C6 is not relabelled as C6.0. All 14 archived rows, including reciprocal NRXN1–NLGN1 entries, remain in source order. The extra right-hand annotation columns and compartment key are omitted from this poster view. Their full content remains in Detailed layout, the source table and exported TSV/JSON.

Gene names have explicit up/down arrows for cKO versus WT. Color encodes saved log2(cKO/WT); the dotplot additionally uses area proportional to absolute log2 fold change, with a numerical size key. Dot area is independent of the color-limit control and does not encode detected fraction, LIANA rank, FDR or interaction strength. Blank cells indicate an endpoint not represented in that source row.

A single molecular tip identifies the receptor end, double tips identify adhesion partners; these do not indicate synaptic transmission or changes in inhibition. D = direct support, S = binding screen, I = indirect pathway crosstalk, U = unverified binding. U and I remain tip-free. APP–GRM7 and PENK–GRM7 retain U; SLIT2–DCC retains I. All specific local P60 contacts remain predictions.

SVG uses editable text and vector elements without embedded images. All previously available data exports and full-audit controls are retained. The scientific source data and fitted models are unchanged.

## Ligand/receptor labels

The role-label option adds L (ligand), R (receptor), T (binding target), A (adhesion partner) and ? (unresolved role) next to gene names. The middle header explicitly sets CA1 on the left and interneurons on the right. Molecular arrowheads and evidence tiers are unchanged.

PTN from both CA1 sublayers is paired with IN C1 PTPRZ1; deep-CA1 SLIT1 with IN C6 ROBO1. Reverse candidates include IN C6 CNTN3 with CA1 PTPRG (adhesion-associated ligand/receptor roles), IN C6 SLIT2 with superficial APP or superficial/deep PLXNA1 (SLIT-C qualification), and IN C1 FSTL5 with superficial CNTN5 (screen-supported binding target, not a conventional signalling receptor). NRXN1–NLGN1 is labelled A/A rather than forcing reciprocal resource labels into a soluble ligand/receptor model.

APP–GRM7 and PENK–GRM7 remain U (unverified) with no directional tip; SLIT2–DCC remains I (indirect). An established receptor protein does not establish that the other gene is its direct ligand. In particular, DCC is a netrin receptor and GRM7 a glutamate receptor. Local P60 contacts remain predictions.
