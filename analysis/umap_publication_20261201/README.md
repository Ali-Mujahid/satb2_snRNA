# Publication UMAP controls

Display/export work only. Existing coordinate, count, annotation, membership and
DESeq2 payloads are preserved. No embedding or statistical model is refitted.

## Evidence and figure specification

- Input: the main atlas's hash-verified `coordinates_shard` for each selected tool,
  branch and population; exact nucleus IDs and the existing display exclusions.
- Original Seurat full cohort: 27,703 CA1/ProS nuclei and 8,911 inhibitory nuclei.
- Seurat inhibitory views: 20 original parent clusters, or 22 displayed categories
  when the existing C6 parent is split into its three saved subgroups.
- Coordinate meaning: an existing Harmony/unintegrated embedding, never spatial
  or anatomical coordinates. CA1 C8 remains separate as CA1–prosubiculum.
- Figure form: one mark per selected nucleus, natural cluster-ID order in the
  key, optional editable ID/name labels, optional axes, quiet white background.
- Dimensions: default 178 × 120 mm plot region; a legend adds space. Type defaults
  to 8.5 pt for cluster labels and 8 pt for the key. Mark diameter is independent
  of physical figure size. No sample-size-based thinning is performed.
- SVG: vector circles/squares and live text, with source fingerprint, coordinate
  hash, exact category colors, layout notice and export settings in metadata.
- PNG: rendered directly from the same nucleus scene at 300, 600 or 1,200 dpi;
  correct pHYs resolution metadata. Explicit 100-megapixel / 16,000-edge guard;
  SVG remains available for larger figures. No screen-canvas enlargement.
- Screenshot-matched color preset: the user's CA1 layer-view screenshot from
  14 November and inhibitory re-annotation screenshot from 22 November. Colors
  were read from solid legend swatches after converting their embedded display
  profiles to sRGB. `screenshot_palette.json` records input hashes, sampled
  rectangles and every hex value. The original screenshots are not uploaded.
  Seurat IDs are never transferred to Scanpy.
- CA1: deep blue `#3288bd`, superficial red `#d53e4f`, mixed orange `#fdae61`,
  unassigned/conflict `#e6f598`. As in the supplied screenshot, C8 also uses red,
  but retains its separate revised CA1–prosubiculum label and category; color
  reuse does not merge identities or change any saved fit.
- IN: C1 orange, C2 pink, C6.0 teal, C6.1 bright green, C6.2 pale green, with
  all other cluster swatches preserved from the screenshot. The unsplit C6
  parent uses the C6.0 teal swatch.
- Figure-name preset reuses existing display names, including
  expression-enriched / mixed / unresolved qualifiers. This is a display alias,
  not a new annotation. Original labels remain in source metadata/key.

## Compact and custom organization

The new inhibitory 85% button moves cluster centers 15% closer while retaining
the internal shape and all nuclei. The existing packing, rotation, reflection,
manual translation and reset controls remain available. C6 subgroups can be
positioned individually in their own display scope. Every altered exported
layout carries a visible notice and its full transformation in SVG metadata.
Only original geometry is suitable for interpreting UMAP distances. Compact
islands may overlap, and packing cannot establish biological neighbors.

## Controls and downloads

The card above the UMAPs controls physical size, dpi, nucleus diameter, shape,
opacity, tool visibility, label font/color/halo, legend position/columns/font,
title, transparency, plot border and export frame. A selected cluster's color,
UMAP-only name and label offset can be edited without changing cell-type keys.
The exact color key and complete settings are downloadable. SVG and PNG buttons
sit beside each UMAP's existing PDF button.

Entry views: `?view=publication-ca1`, `?view=publication-inhibitory`, and
`?view=publication-inhibitory-c6`.

## Verification

`node tests/umap_publication.cjs` uses actual saved local data to verify complete
SVG nucleus counts, IDs, exact colors, editable escaped text, independent physical
type/mark size, WT/cKO frame agreement, source recovery after compaction and
unchanged coordinate objects. Existing display, C6, arranger and fit-semantics
regressions are retained. The projection regression now uses the configurable
aspect ratio rather than a hard-coded 430-pixel height. The arranger's visibility
assertion applies to the arranger itself, allowing the separate export card's
advanced controls to collapse.

Actual SVGs are rendered with librsvg/Sharp and inspected at final display size,
including a grayscale inhibitory view. Live browser controls and downloads are
checked separately after deployment.

Live acceptance on 2 December 2026 confirmed the CA1 SVG (27,703 marks),
compact C6-split SVG (8,911 marks), editable SVG text and an 8,409 × 8,249 PNG
with 1,200-dpi metadata. Numeric inputs now apply on input and on change;
`tests/umap_publication_controls.cjs` exercises those actual handlers.
