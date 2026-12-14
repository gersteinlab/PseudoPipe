# Data: what is in the repository, what to download, what is lab-internal

All inputs live under `<inputDir>/data/` (the layout the pipeline's configs expect). `bin/downloadInputs.sh` fetches the public
ones, installs the PseudoPipe v1 call set (the copy of record in `data/controls/`, or the one you give with `--v1-calls FILE`) and,
with `--example`, the chr21 example bundle (release asset `example_chr21.tar.gz`). The repository itself carries only the two small
items of record listed below: the v1 call set and the chr21 result.

## Public inputs (fetched)

| input | source | version | size | role | production md5 |
|---|---|---|---|---|---|
| human proteome `Homo_sapiens.GRCh38.pep.all.fa` | ftp.ensembl.org/pub/release-114/fasta/homo_sapiens/pep/ | Ensembl 114 (production copy of 2025-10: 123,845 sequences) | 82 MB | MMseqs2 query set and parent pool (always the whole proteome) | `7c296382bb63a09bb02f3da310bce974` |
| *note* | | **Ensembl re-published this release-114 file**: the 2026-12-09 download has 123,887 sequences (md5 `60b931f072360ee735c7c9e1b18c055d`; 141 ids added, 99 removed, 777 headers changed (one of them in `gene_biotype`), and 2,329 shared ids with a different amino-acid sequence, six with a different length; the two local copies differ and we attribute this to Ensembl's re-publication of the release-114 file, which the files alone cannot prove). The example bundle therefore carries the production copy (`Homo_sapiens.GRCh38.pep.all.production.fa.gz`, 15 MB), which `--example` installs; a plain download seeds against the current file and may differ by a few parents | | | |
| soft-masked chromosomes `Homo_sapiens.GRCh38.dna_sm.chromosome.<N>.fa` | …/fasta/homo_sapiens/dna/ | Ensembl 114 | ~46 MB (chr21) | seed search only | chr21 `d2e160700d55d211345551d7086fac6e` |
| unmasked chromosomes `Homo_sapiens.GRCh38.dna.chromosome.<N>.fa` | same | Ensembl 114 | ~46 MB (chr21) | stages 6 and 12, GeneWise windows, OD-18 | chr21 `e5949317dd94da24eee7c3b9586460d1` |
| `gencode.v48.annotation.gtf` | ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_48/ | GENCODE v48 | 1.7 GB | stage-2 exon mask, CDS filter, v48 labels, gene-type context | — |
| `gencode.v48.2wayconspseudos.gtf` | same | GENCODE v48 | 3 MB | 2-way consensus pseudogene label (report-only) | `4add1ff88b0071c8e5f18ce44898c019` |
| `gencode.v27.annotation.gtf`, `gencode.v43.annotation.gtf`, `Homo_sapiens.GRCh38.114.gtf` | GENCODE releases 27/43; ftp.ensembl.org/pub/release-114/gtf/ | | 1.1 + 1.5 + 1.7 GB | report-only labels (`--with-report-gtfs`) | — |
| UCSC RepeatMasker `rmsk.txt.gz` | hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ | unversioned upstream | 148 MB | repeat filter (repeat_overlap_frac < 0.5) and `rmsk_frac` | `b2e108b535550ba9e3cf83c77417380f` (download of 2026-09) |
| `uniprot_sprot.fasta` | ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/ | current release (production: file of 2025-10, 573,661 entries) | 274 MB | reporting (gene names of Foldseek hits) | — |
| Foldseek databases CATH50, PDB, AFDB/Swiss-Prot | `foldseek databases` | production: CATH50 v4.3.0; PDB snapshot 2025-01-01 (`pdb100.tar.gz` md5 `aefd75e0a5d6acbe8a2b7791b53eb479`); AFDB/Swiss-Prot v6 2025_03 | 1.9 + 4.3 + 2.5 GB | fold recognition | the registry serves current builds |
| ColabFold 1.5.5 + AlphaFold2-ptm parameters | SBGrid module or `pip install 'colabfold[alphafold]==1.5.5'` + `python -m colabfold.download` | 1.5.5 | 5.3 GB params | fold | — |
| ColabFold MSA server | public API (UniRef30 + environmental) | not versioned | — | MSAs (network access from the MSA job's node) | — |

## Shipped in the repository (`data/controls/`, `data/example/chr21_record/`, `config/`)

The v1 call set has two options: the copy below, which the results of record were built on (`downloadInputs.sh` installs it as
`<inputDir>/data/pseudopipe_output/YJ/Homo_sapiens.GRCh38.pgene.txt`, the path the configs expect), or your own PseudoPipe run
(https://github.com/gersteinlab/PseudoPipe) given with `--v1-calls FILE` in the same `pgene.txt` format; a different set defines a
different not-in-v1 universe, so counts then differ from the chr21 record by design. The ancient-recovery gate of the lab's run is
not part of the package: no script reads a table of ancient loci; the lab's 2026-06 table (judged dated) stays only in the example
bundle.

| file | size | role | provenance |
|---|---|---|---|
| `data/controls/Homo_sapiens.GRCh38.pgene.PseudoPipe-v1.2025-10-06.txt` | 1.2 MB, 15,973 calls | the PseudoPipe v1 call set the results of record were built on: defines the not-in-v1 universe (installed as `Homo_sapiens.GRCh38.pgene.txt`, see above) | a collaborator's PseudoPipe v1 run of October 2025 on the Ensembl GRCh38 proteome (tfasty35; Ensembl release not recorded); not the pseudogene.org download. md5 `b0f5afd39a4cec45f7cc1fd2f7112c5c` |
| `config/selector_config.json` | 2.6 KB | every selector parameter (frozen 2026-09-15; the lab's `PREREGISTERED_CONFIG.json`) | md5 `9e440be14d1ca2735f385dc7ff6d220a` |
| `config/production_panel.stub.tsv` | header only | stands in for the lab's 4-chromosome production comparator (reporting) | — |
| `data/example/chr21_record/` | 4 tables + `PROVENANCE.txt`, 190 KB | the chr21 result of record for reading: `positives_table.tsv` (the final per-object table: CALL and vetting flags for each of the 138 folded objects, 16 positive), `calls_A.tsv` (the raw CALL table: Foldseek E, 3Di-TM, mean pLDDT; the package writes it as `structure/calls.tsv`), `peptides_fold.fa` (the 127 peptides folded), `poolD_gw.chr21.tsv` (the 309 low-identity candidates entering the rescue chain; the package's `frontend/results/poolD.tsv`); the files keep the production run's names | `pilot_gw/results/chr21`, run 2026-09-23/29 |
| `expected_chr21/` (in `example_chr21.tar.gz`; installed to `<inputDir>/data/example_chr21/expected_chr21/`) | 14 files, ~504 KiB (516 KB) | the full production chr21 record the acceptance comparison (Step 10) joins against; the check reads 9 of the 14 files; the record keeps the production run's file names (`frontend_pass_gw.chr21.tsv` = the package's `frontend/results/frontend_pass.tsv`, `denovo_loci_21.tsv` = `loci_21.tsv`, `phaseF_objects_run.tsv` = `objects.tsv`, `od18_run.tsv` = `cds_guard.tsv`, `calls_A.tsv` = `structure/calls.tsv`), mapped by `compare_to_record.py` | `pilot_gw/results/chr21`, run 2026-09-23/29 |

## The chr21 example bundle (release asset `example_chr21.tar.gz`, 19 MB compressed; `downloadInputs.sh --example`)

Asset: `https://github.com/xyu67/Pseudopipe_rescue_panel/releases/download/v1.0-rc1/example_chr21.tar.gz` (md5 `78177d104b241101713b6a7f91ff2f09`, 36 entries under `example_chr21/`). While the repository is private, download it with `gh release download v1.0-rc1 -p example_chr21.tar.gz` and pass the unpacked folder with `--example-from`.

| file | rows / size | installed as |
|---|---|---|
| `Homo_sapiens.GRCh38.pep.all.production.fa.gz` | 15 MB | `data/reference/Human/Homo_sapiens.GRCh38.pep.all.fa` — the production proteome (see the note above) |
| `ppipe_exons_hits.chr21.bed` | 102,741 rows, 10 MB | `data/pseudopipe_output/ppipe_exons_hits.bed` — the lab's PseudoPipe v1 TBLASTN hit table, chr21 only (the selector's `blast-source` step, second seed source). Genome-wide: rebuild with `ext/helpers/convert_tblastn_hits.py` from PseudoPipe v1 `blast_output/split*.Out` |
| `gencode.v48.annotation.chr21.gtf`, `gencode.v48.2wayconspseudos.chr21.gtf` | 49,903 / 130 lines | `data/reference/Human/gencode.v48.*.gtf` (only when the full files are absent) |
| `gw_pseudo_v27/v43/v48/ensembl.chr21.bed`, `gw_cds.chr21.bed`, `gw_allgenes.chr21.bed` | 183-185 / 8,908 / 1,134 rows | `data/annotation_beds/gw_*.bed` (marked as slices) |
| `rmsk.hg38.chr21.bed` | 64,812 rows | `data/reference/rmsk/rmsk.hg38.genome.bed` (chr21 only) |
| `cds_protein_coding_chr21.bed` | 2,604 rows | lane `frontend/ref/` (saves the CDS cache build) |
| `Homo_sapiens.GRCh38.pgene.txt`, `FINAL_ancient_real_pseudogenes_UCSCliftover.tsv` | 1.2 MB + 88 KB | not installed: a copy of the v1 call set, and the lab's 628-locus ancient-locus table (Ensembl ancient pseudogenes validated by UCSC liftOver, 2026-06; the ancient-recovery gate that read it is not part of the package, so nothing reads it), kept in the bundle for completeness |
| `expected_chr21/` | 14 files, 516 KB | `data/example_chr21/expected_chr21/` -- the production chr21 record for `genResults.sh --compare` (the acceptance check reads 9 of them) |
| `checkpoint_stage14_chr21/` | 2 GFFs | optional: start at the front end without running the sequence stages |
| `MD5SUMS.txt` | | verified by `downloadInputs.sh`; a mismatch aborts the installation of the bundle (`--force-bundle` overrides) |

Redistribution: the v1 call set and the TBLASTN hit table are lab-derived files shared with the collaborator's permission for
the example; please cite the PseudoPipe paper when using them. The production chr21 record (`expected_chr21/` in
the bundle, `data/example/chr21_record/` in the repository) and the derived BED/GTF slices of the bundle are this lab's own research outputs, distributed under the
repository's licence (Apache-2.0, `LICENSE`/`NOTICE`); the public inputs they derive from (Ensembl, GENCODE, UCSC, UniProt, PDB, CATH,
AFDB) keep their own terms.
