# PseudoPipe

To use PseudoPipe, choose a version from one listed below (PseudoPipe_v2 recommended). See README of the chosen version for instructions.

| Folder name | Description | Python version | BLAST version |
| --- | --- | --- | --- |
| PseudoPipe_v2 | The newest version of PseudoPipe (2026) with the same algorithm as PseudoPipe2006 but updated dependencies | <= Python 3 | <= BLAST 2.16 | 
| PseudoPipe_conda | Conda-installable packaging of PseudoPipe_v2 -- same algorithm and dependency versions, installed via `conda build`/`conda install` instead of manual setup | <= Python 3 | BLAST 2.16.0 |
| PseudoPipe_v2_gff | PseudoPipe_v2 with exon masks built from a single GTF/GFF3 annotation instead of the six Ensembl MySQL dump tables -- same algorithm; reproduces PseudoPipe_v2's calls exactly with an Ensembl GTF, and also supports non-Ensembl annotations (e.g. CHM13/T2T) | <= Python 3 | <= BLAST 2.16 |
| PseudoPipe_v1 | The original legacy PseudoPipe| Python 2 |BLAST 2.2.13 |
| PseudoPipe_benchmark | Use for benchmarking to ensure consistency during translation from Python 2 to 3 or for research purposes  | Python 3|BLAST 2.2.13 |


Contact: for any questions please email yunzhe.jiang@yale.edu or yuxii.zhang@mail.utoronto.ca 