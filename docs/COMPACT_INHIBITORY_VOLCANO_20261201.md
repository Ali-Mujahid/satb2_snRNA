# Compact inhibitory C1/C6 volcano controls

The saved Seurat volcano reader now has adjacent superficial CA1, deep CA1,
inhibitory C1 and original inhibitory C6 buttons. Direct compact C1/C6 links sit
beside the CA1 layer volcano link in the main atlas, marker tab and CA1 sublayer
page. `?preset=small#in_c1` and `?preset=small#in_c6` open 480 × 380 px panels.
An initial inhibitory hash also starts compact when no explicit preset is given.

Use the controls for figure dimensions in millimetres or pixels, dot radius and
opacity, gene-label size and colour, up/down/background colours, X/Y limits and
ticks, adjusted-P threshold, fold-change cutoff and independent dotted guides.
Figure reflow preserves the selected dot radius and label size. SVG/PDF/PNG and
the existing gene-list/settings exports use the current plot.

The individual-gene editor accepts a symbol or stable ID, applies optional dot
and label colours, and can add that gene to the labels. Per-gene colours are
kept separately for each population and round-trip in plot settings. A note
discloses that custom colours override the up/down palette. Source statistics,
DEG classification and downloaded model tables are unaffected. Ambiguous symbols
require a stable ID; unknown IDs and invalid saved colour values are rejected.

The existing full six-WT/six-cKO fits remain unchanged: C1 has 27 DEGs (11 up,
16 down); parent C6 has 22 (4 up, 18 down), at the original FDR < 0.05 and no
fold-change cutoff. The C6.0 subpopulation and mouse-subset fits are separate.
Unavailable adjusted P values remain unavailable. Changing display thresholds
does not rerun DESeq2.

Validation: the existing native CA1, CA1 LR sizing and inhibitory LR checks,
plus `node tests/compact_inhibitory_controls.cjs`, verify counts, immutable source
fits, fixed mark sizes across dimensions, colour overrides and invalid settings.
