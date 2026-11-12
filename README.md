# PseudoPipe

To use PseudoPipe, choose a version from the list below (PseudoPipe2.0 recommended). See the README of the chosen version for instructions.

| Folder name | Description | Python version | BLAST version | Annotation type |
| --- | --- | --- | --- | --- |
| PseudoPipe2.0 | The newest version of PseudoPipe (2026) with the same algorithm as PseudoPipe2006 but updated dependencies | Python 3 | BLAST+ 2.16.x | a GTF/GFF3 annotation, or the six Ensembl MySQL dump tables |
| PseudoPipe_conda_v2.1 | Conda packaging of PseudoPipe2.0 -- same algorithm and dependency versions, installed with `conda install` so BLAST+, tfasty35 and bedtools are resolved automatically | Python 3 | BLAST+ 2.16.x | a GTF/GFF3 annotation, or the six Ensembl MySQL dump tables |
| PseudoPipe1.0 | The original legacy PseudoPipe | Python 2 | BLAST 2.2.13 | six Ensembl MySQL dump tables |
| PseudoPipe_benchmark | PseudoPipe1.0's algorithm, used to verify that the Python 2 to 3 translation changed no results; see [PseudoPipe_benchmark/README.md](PseudoPipe_benchmark/README.md) | Python 2 | BLAST 2.2.13 | six Ensembl MySQL dump tables |

## Annotation input

PseudoPipe2.0 and PseudoPipe_conda_v2.1 accept the annotation either way, and
pick the route from what the input directory holds:

- `gff/` — one `.gtf`, `.gff3` or `.gff` file, plain or gzipped. Works for any
  organism or assembly with such an annotation, including CAT/Liftoff
  annotations such as CHM13/T2T.
- `mysql/` — the six Ensembl MySQL dump tables, as earlier releases required.

Both produce the same exon masks; with an Ensembl GTF the two routes give the
same pseudogene calls. Supplying both directories is refused, so the source of
the masks is never ambiguous.

Earlier releases shipped the GFF route as separate `PseudoPipe_v2_gff` and
`PseudoPipe_conda_gff` trees. Those are merged into the two versions above; the
standalone trees are preserved at the `gff-trees-pre-merge` tag.

Contact: for any questions please email yunzhe.jiang@yale.edu or yuxii.zhang@mail.utoronto.ca
