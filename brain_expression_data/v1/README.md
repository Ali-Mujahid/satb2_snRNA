# Public brain expression project

Open the [project](https://ali-mujahid.github.io/satb2_snRNA/brain-expression/) in the SATB2 single-nucleus atlas. The [report and downloads](https://ali-mujahid.github.io/satb2_snRNA/brain-expression/Report.html) include source links, a screening log, numeric tables, and cell-type UMAP galleries. See the [methods](../../site/brain-expression/Methods.md) for units, eligibility and limits.

The map, genes and results folders hold compressed binary files for the web reader. Files can span multiple numbered chunks. The client loads the byte ranges listed in its index only after verifying the SHA-256 of each chunk. For a local checkout, run the standard-library Python helper with the v1 directory as working directory. It restores the numbered data to files in a new directory.

    python3 unpack.py restored

The first line of each map or genes file is a JSON header. A deflate stream follows. Map arrays store little-endian float32 expression, uint16 coordinates with 65535 for missing, and zero-based categorical indices in header order with 16-bit arrays first, then 8-bit arrays. Single-category labels require no array. The gene arrays use the element types in the header and four-byte alignment. Results files are restored exactly as served. Unit identifiers are recoded within each view. Please cite original sources and respect each dataset’s terms.
