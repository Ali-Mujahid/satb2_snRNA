# Reported GO and pathway enrichment bars

`site/enrichment_bars/` renders the two tables supplied by the user on
1 December 2026 in the style of the third supplied horizontal-bar example.
It is a visualization of reported results, not a new enrichment analysis.

- Shared CA1 up: SynGO synapse adhesion (10 hits; q=2.18e-6) and synapse
  organization (26; 7.5e-6).
- Shared CA1 down: SynGO synapse organization (24; .00201), GO dendrite
  development (22; .00274), Reactome ECM proteoglycans (5; .0167) and Eph/ephrin
  signaling (5; .0383).
- Parent inhibitory C6 down: cell–cell adhesion (6; .0370), homophilic adhesion
  (4; .0228), negative chemotaxis (3; .0313) and neuron-projection regulation
  (6; .0370). This is an exploratory reconstructed-background sensitivity.
- C1 has no corrected ORA term in the supplied sensitivity; no pathway bars
  or P values have been assigned to gene-level examples.

The CA1 screenshot reports a common 13,126-gene background and a 564-gene shared
list; this report-specific list is not substituted into the existing saved
CA1 or inhibitory volcano fits. C6's original tested universe and canonical
term IDs were unavailable in the supplied material. Statistics retain the
precision shown in the screenshots. Per-term tested-gene denominators were
not supplied, so bars show hit counts without fabricated denominators.

The viewer separates CA1 up/down and exploratory C6; labels identify SynGO,
GO and Reactome. Controls change colours, display titles/terms, font/row size,
width, ordering, annotations, X maximum and the adjusted-P threshold. The
threshold filters rows without editing P values. A too-small X maximum is
rejected instead of clipping the bars. Source names and values remain in TSV
downloads. SVG, vector PDF, 3× PNG and display-settings exports are provided.

`node tests/enrichment_bars.cjs` verifies the reported values, transforms,
background qualifications, absence of invented C1 bars and immutability
under presentation changes. The main atlas, CA1 sublayer page, volcano reader
and Neuroday poster editor link to the new viewer.
