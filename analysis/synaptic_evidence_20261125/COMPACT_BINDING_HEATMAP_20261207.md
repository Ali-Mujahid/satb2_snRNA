# Compact binding audit heatmap

This is a display-only addition to the existing synaptic-evidence explorer. It
does not rerun LIANA, DESeq2 or the binding review, and does not change any saved
RNA effect, FDR, compartment assignment or evidence tier.

## Evidence and visual specification

- Source: `results/data.json`, `results/binding_audit.json` and the existing
  source-bound `pairRoles` payload created by `build_reader.py`.
- Preserve all 14 archived population rows and their order, including both
  reciprocal NRXN1–NLGN1 resource records. These are 10 distinct molecular pairs.
- Four matrix columns: superficial CA1 C2+C3 (C8 excluded), deep CA1 C1+C5,
  inhibitory C1 and original parent C6.
- Each active tile names the expressing gene and its cKO/WT RNA direction.
  Its fill encodes the saved log2 fold change on one symmetric diverging scale.
  Numerical values can be hidden without changing color, signs or source data.
- An inactive tile is not an endpoint in that archived row; it does not mean
  undetected expression, zero expression or an absent biological connection.
- Binding status is categorical. It is not encoded as a numerical strength.
- Molecular arrows use reviewed ligand-to-receptor orientation or double tips
  for adhesion partners. Unverified and indirect links remain tip-free.
- The separate pre-to-post column preserves only the two existing, reciprocal
  NRXN1–NLGN1 predicted excitatory records. All other synaptic orientations stay
  unresolved. Neither arrow column establishes inhibition or a local contact.
- Full short compartment clauses from the supplied audit are retained once per
  protein in a numbered key. Full review text, sources, FDRs, native LIANA roles
  and original support fields remain in the existing data table and TSV.
- Default web/poster figure: 1,120 × 852 CSS px, body text 13 px. Size controls
  reflow the composition without scaling the requested body font. Very large
  text imposes a minimum width to avoid collisions. The default retains the
  full compartment key; it can be hidden by the user for a smaller panel.
- Formats: vector SVG, PNG at 2×/4×/6×, PDF, full current-row TSV and plot-state
  JSON. Default PNG is 4×. The shared legacy export path is reused.
- Style anchors: Astra sparse table/heatmap grammar; direct text and arrows
  preserve meaning in grayscale. Colors remain adjustable in the existing
  appearance controls. No confidence intervals are invented for saved effects.

## Validation

`tests/synaptic_binding_heatmap.cjs` checks every source row, gene, raw fold
change, binding tier and both direction types; all compartment clauses; source
immutability; empty and filtered views; color/size controls; and reduced figure
area. Existing binding-audit and figure-export regression tests also apply.
Default, narrow, larger-text and grayscale renders are reviewed at native size.
The public reader is rebuilt from the same self-contained offline source and
loaded using its exact SHA-256 integrity value and immutable release tag.

The four RNA columns are a compact quantitative summary of the original audit,
not an interaction-strength heatmap. No new binding or circuit claim is made.
