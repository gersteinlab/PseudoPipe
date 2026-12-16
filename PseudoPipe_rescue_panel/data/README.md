# Input files and sources

[Step 3](../README.md#step-3-download-the-inputs) installs every input in `$RUN_DIR/input/`, inside the run folder
that you chose in [Step 2](../README.md#step-2-define-the-working-directory-and-analysis-scope). The clone’s [pseudopipe/](pseudopipe/) and
[example/chr21_record/](example/chr21_record/) directories hold the bundled calls and reference results.

## Genome-wide downloads

Use the [Step 3 commands](../README.md#step-3-download-the-inputs) on a node with internet access.
Allow about 20 GB of RAM for Foldseek database installation. The downloader copies the
[paper’s call set](#files-in-the-clone) by default and reuses any calls already installed.

[The downloader](../bin/downloadInputs.sh) fetches the files linked below. Use the links to inspect
the sources or recover individual files. For a manual download, decompress the `.gz` files **except
`rmsk.txt.gz`** and use the exact paths below. The downloader reuses nonempty files.

| Source | Installed path under `$RUN_DIR/input/` | Purpose |
| --- | --- | --- |
| [Ensembl 114 proteome](https://ftp.ensembl.org/pub/release-114/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz) | `reference/Human/Homo_sapiens.GRCh38.pep.all.fa` | All human proteins for the seed search and parent selection (82 MB). |
| [Ensembl 114 soft-masked DNA](https://ftp.ensembl.org/pub/release-114/fasta/homo_sapiens/dna/) | `reference/Human/chromosomes/Homo_sapiens.GRCh38.dna_sm.chromosome.<N>.fa` | Seed search, one file per chromosome (46 MB for chr21). |
| [Ensembl 114 unmasked DNA](https://ftp.ensembl.org/pub/release-114/fasta/homo_sapiens/dna/) | `reference/Human/chromosomes/Homo_sapiens.GRCh38.dna.chromosome.<N>.fa` | Realignment, GeneWise and coding-sequence checks (46 MB for chr21). |
| [GENCODE v48 annotation](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_48/gencode.v48.annotation.gtf.gz) | `reference/Human/gencode.v48.annotation.gtf` | Exon masking, coding sequence filters and gene annotations (1.7 GB). |
| [GENCODE v48 consensus pseudogenes](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_48/gencode.v48.2wayconspseudos.gtf.gz) | `reference/Human/gencode.v48.2wayconspseudos.gtf` | Two-way consensus pseudogene labels (3 MB). |
| [GENCODE v27](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_27/gencode.v27.annotation.gtf.gz) | `reference/Human/gencode.v27.annotation.gtf` | Pseudogene overlap labels (1.1 GB). |
| [GENCODE v43](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_43/gencode.v43.annotation.gtf.gz) | `reference/Human/gencode.v43.annotation.gtf` | Pseudogene overlap labels (1.5 GB). |
| [Ensembl 114 annotation](https://ftp.ensembl.org/pub/release-114/gtf/homo_sapiens/Homo_sapiens.GRCh38.114.gtf.gz) | `reference/Human/Homo_sapiens.GRCh38.114.gtf` | Pseudogene overlap labels (1.7 GB). |
| [UCSC RepeatMasker](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz) | `reference/rmsk/rmsk.txt.gz` | Repeat overlap filter and `rmsk_frac` (148 MB). |
| [UniProt Swiss-Prot](https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz) | `reference/uniprot_sprot.fasta` | Gene names for Foldseek matches (274 MB). |

Replace `<N>` with `1` through `22`, `X` or `Y`. Use both DNA files for each chromosome.
The `--with-report-gtfs` option fetches GENCODE v27, v43 and Ensembl 114. All three are required
for a fresh genome-wide run because the Step 7 filter checks the resulting BED files.

The same command invokes `foldseek databases` to install three databases. Each prefix in the
following table represents several files, including a `.dbtype` file. Let Foldseek install them.

| Database archive | Prefix under `$RUN_DIR/input/foldseek_dbs/` | Reference build | Size |
| --- | --- | --- | --- |
| [CATH50](https://foldseek.steineggerlab.workers.dev/cath50.tar.gz) | `cath50` | v4.3.0 | 1.9 GB |
| [PDB](https://foldseek.steineggerlab.workers.dev/pdb100.tar.gz) | `pdb` | 2025-01-01 | 4.3 GB |
| [AFDB/Swiss-Prot](https://foldseek.steineggerlab.workers.dev/afdb_swissprot.tar.gz) | `afdb_swissprot` | v6 2025_03 | 2.5 GB |

**Network access.** The download node needs HTTPS access to `ftp.ensembl.org`, `ftp.ebi.ac.uk`,
`ftp.uniprot.org` and `foldseek.steineggerlab.workers.dev`. The script uses HTTP for `hgdownload.soe.ucsc.edu`. If your
site allows only HTTPS, save the linked UCSC file at the path shown and rerun the downloader.
The [chr21 bundle](#chr21-example-bundle) also needs GitHub access unless supplied locally.
[Step 0](../README.md#set-up-colabfold) installs ColabFold and its weights separately.
[Step 4](../README.md#step-4-check-the-installation) checks the public MSA server from a CPU node.

## Files copied, supplied or generated

[PseudoPipe v2](https://github.com/gersteinlab/PseudoPipe/tree/main/PseudoPipe2.0) produces two inputs for the rescue panel.
For a custom run, use both files from the same GRCh38 analysis.

- **Raw hits.** Use `blast/output/split*.Out` across all 24 chromosomes in standard 12-column BLAST `outfmt 6` format.
- **Final calls.** Pass the 14-column, tab-separated `*.pgene.txt` file to `--v1-calls`, the current option for a custom call set.
  Keep the header and use chromosome names such as `21` and `X`. The [v2 example](https://github.com/gersteinlab/PseudoPipe/blob/main/PseudoPipe2.0/README.md#step-10-generate-final-results) names this file `Homo_sapiens_3.0.pgene.txt`.

After [Step 3](../README.md#step-3-download-the-inputs), both PseudoPipe files are in `$RUN_DIR/input/pseudopipe/`.
The repository provides the pair that the reference run used, from two collaborators’ PseudoPipe runs on GRCh38: the
genome-wide hit table, converted from the TBLASTN output of a June 2025 run (1.78 GB, about 18 million hits; a release
asset of about 390 MB compressed, downloaded by the `wget` line in Step 3), and the calls of an October 2025 run.

| File or directory | Source or creation step |
| --- | --- |
| `pseudopipe/Homo_sapiens.GRCh38.pgene.txt` | Step 3 copies the [bundled calls](pseudopipe/Homo_sapiens.GRCh38.pgene.PseudoPipe-v1.2025-10-06.txt) or your `--v1-calls` file. Step 7 excludes overlapping loci. |
| `pseudopipe/ppipe_exons_hits.bed` | The `wget` line of Step 3 installs the bundled hit table, or [the converter](../ext/helpers/convert_tblastn_hits.py) builds it from your `blast/output/` folder (`--blast-dir`). |
| `reference/Human/` and `reference/Human/chromosomes/` | Step 4 adds `.fai` indexes for the proteome and each unmasked chromosome FASTA. |
| `annotation_beds/` | Step 4 builds `gw_cds.bed`, `gw_allgenes.bed`, `gw_pseudo_v27.bed`, `gw_pseudo_v43.bed`, `gw_pseudo_v48.bed` and `gw_pseudo_ensembl.bed`. |

## Reference versions and checksums

The October 2025 reference proteome has 123,845 sequences. A December 9, 2026 download from the same
Ensembl 114 URL has 123,887 sequences (MD5 `60b931f072360ee735c7c9e1b18c055d`). The two copies differ
by 141 added IDs, 99 removed IDs, 777 changed headers (one `gene_biotype` change) and 2,329 shared IDs
with changed amino acid sequences, including six length changes. This can affect parent selection.
The chr21 bundle includes the reference copy. The October 2025 Swiss-Prot file had 573,661 entries.
The UCSC table, Swiss-Prot release and Foldseek registry can change over time.

| Reference file | MD5 |
| --- | --- |
| Ensembl 114 proteome (October 2025) | `7c296382bb63a09bb02f3da310bce974` |
| Soft-masked chr21 FASTA | `d2e160700d55d211345551d7086fac6e` |
| Unmasked chr21 FASTA | `e5949317dd94da24eee7c3b9586460d1` |
| `gencode.v48.2wayconspseudos.gtf` | `4add1ff88b0071c8e5f18ce44898c019` |
| `rmsk.txt.gz` (September 2026) | `b2e108b535550ba9e3cf83c77417380f` |
| `pdb100.tar.gz` (2025-01-01) | `aefd75e0a5d6acbe8a2b7791b53eb479` |

## Files in the clone

The bundled calls are from a collaborator’s October 2025 PseudoPipe run on the Ensembl GRCh38
proteome using `tfasty35`. The Ensembl release was unrecorded. Substituting your own `pgene.txt`
with `--v1-calls FILE` changes which loci are excluded. Use the bundled calls for the chr21 comparison.

| File in the clone | Contents |
| --- | --- |
| [PseudoPipe call set](pseudopipe/Homo_sapiens.GRCh38.pgene.PseudoPipe-v1.2025-10-06.txt) | 15,973 calls (1.2 MB). MD5 `b0f5afd39a4cec45f7cc1fd2f7112c5c`. |
| [selector_config.json](../config/selector_config.json) | Parent selection parameters from `PREREGISTERED_CONFIG.json`, frozen September 15, 2026 (2.6 KB). MD5 `9e440be14d1ca2735f385dc7ff6d220a`. |
| [production_panel.stub.tsv](../config/production_panel.stub.tsv) | Header for the four-chromosome comparison used in the reference report. |
| [chr21_record/](example/chr21_record/) | Four reference files and [provenance](example/chr21_record/PROVENANCE.txt) from September 23–29, 2026 (190 KB). |

The chr21 record has `poolD_gw.chr21.tsv` (309 low-identity candidates), `peptides_fold.fa` (127 distinct
peptides), `calls_A.tsv` (Foldseek E-values, 3Di-TM and mean pLDDT) and `positives_table.tsv` (138 folded
loci, including 16 structural positives). The full comparison files come from the bundle below.

## Chr21 example bundle

Follow the [quick test](../README.md#chromosome-21-quick-test) to install
[example_chr21.tar.gz](https://github.com/xyu67/Pseudopipe_rescue_panel/releases/download/v1.0-rc1/example_chr21.tar.gz)
with `--chr 21 --example`. The archive is 19 MB (MD5 `78177d104b241101713b6a7f91ff2f09`, 36 entries).
If GitHub requires authentication, use the GitHub CLI from the clone after Step 2 of the quick test.

```bash
gh release download v1.0-rc1 -p example_chr21.tar.gz -D "$RUN_DIR"
tar xzf "$RUN_DIR/example_chr21.tar.gz" -C "$RUN_DIR"
"$downloadInputs" --chr 21 --example-from "$RUN_DIR/example_chr21"
```

The script verifies `MD5SUMS.txt` and stops on a mismatch. Download a fresh archive if verification fails.
Both methods also fetch the two chr21 DNA FASTAs, Swiss-Prot and the three Foldseek databases. All installed
paths below are relative to `$RUN_DIR/input/`.

| Bundle contents | Installed location | Size or count |
| --- | --- | --- |
| `Homo_sapiens.GRCh38.pep.all.production.fa.gz` | `reference/Human/Homo_sapiens.GRCh38.pep.all.fa` | 15 MB compressed |
| `ppipe_exons_hits.chr21.bed` | `pseudopipe/ppipe_exons_hits.bed` | 102,741 hits (10 MB) |
| `gencode.v48.annotation.chr21.gtf` and `gencode.v48.2wayconspseudos.chr21.gtf` | `reference/Human/gencode.v48.annotation.gtf` and `reference/Human/gencode.v48.2wayconspseudos.gtf` | 49,903 and 130 lines |
| Four pseudogene BEDs, `gw_cds.chr21.bed` and `gw_allgenes.chr21.bed` | `annotation_beds/gw_*.bed` and a marker file identifying the chr21 subset | 183–185, 8,908 and 1,134 rows respectively |
| `rmsk.hg38.chr21.bed` | `reference/rmsk/rmsk.hg38.genome.bed` and `RMSK_IS_SLICE.txt` | 64,812 rows, chr21 only |
| `cds_protein_coding_chr21.bed` | `example_chr21/cds_protein_coding_chr21.bed`, copied to `$RUN_DIR/output/rescue/frontend/ref/` by `init` | 2,604 rows |
| `expected_chr21/` | `example_chr21/expected_chr21/` | 14 files (516 KB) |

[The quick test’s comparison](../ext/helpers/compare_to_record.py) reads nine files from `expected_chr21/`.
It maps the original filenames to the names produced by this package.

| Reference file | Current file under `$RUN_DIR/output/rescue/` |
| --- | --- |
| `frontend_pass_gw.chr21.tsv` | `frontend/results/frontend_pass.tsv` |
| `poolD_gw.chr21.tsv` | `frontend/results/poolD.tsv` |
| `denovo_loci_21.tsv` | `chr21/loci_21.tsv` |
| `phaseF_objects_run.tsv` | `chr21/objects.tsv` |
| `od18_run.tsv` | `chr21/cds_guard.tsv` |
| `calls_A.tsv` | `chr21/structure/calls.tsv` |

The archive also contains two GFFs in `checkpoint_stage14_chr21/`, `gw_2way.chr21.bed`,
`production_panel.stub.tsv`, a copy of `Homo_sapiens.GRCh38.pgene.txt` and the June 2026
`FINAL_ancient_real_pseudogenes_UCSCliftover.tsv` (628 loci). The standard quick test leaves these
in the archive directory and uses the bundled calls and reporting template from the clone.

## Redistribution

The PseudoPipe call set and TBLASTN hit table are lab-derived files shared with the collaborator’s permission
for the example. Please cite the [PseudoPipe paper](../README.md#references) when using them.
The lab’s chr21 reference results and derived BED/GTF subsets are distributed under the repository’s
[Apache-2.0 license](../LICENSE) and [NOTICE](../NOTICE). The public inputs from Ensembl, GENCODE,
UCSC, UniProt, PDB, CATH and AFDB retain their own terms.
