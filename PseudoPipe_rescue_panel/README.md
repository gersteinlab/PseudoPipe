# PseudoPipe rescue panel

## Introduction

`Pseudopipe_rescue_panel` looks for human pseudogenes that fall below PseudoPipe’s usual detection thresholds.
It searches the GRCh38 genome for copies of protein-coding genes and excludes loci already reported by PseudoPipe v1.

The **sequence panel** identifies single-exon copies that closely match a parent protein but contain a stop codon or
frameshift. For copies with lower sequence identity, the **structure panel** asks whether the reconstructed peptide
can fold into a recognizable protein structure. The pipeline reports the two sets of results separately.

## Run the chromosome 21 example

Start with chromosome 21 (chr21) to check your installation against a reference run. Follow Steps 0–8, then
[generate and check the results](#step-10-generate-and-check-the-results). [Step 9](#step-9-run-all-chromosomes-optional)
explains how to run all 24 chromosomes.

**Workflow**

MMseqs2 search → TFASTY realignment → candidate filtering → sequence and structure assessment → results

The commands below use the scripts in [bin/](bin/). The [core/](core/) directory contains the analysis code,
[ext/](ext/) contains the SLURM jobs and helpers, and [config/](config/) contains the settings. See the
[input guide](data/README.md) for the source, version and purpose of each dataset.

### Step 0. Install the software

Use a Linux cluster with **SLURM**. You need `sbatch` and `squeue` to submit and monitor jobs, and access to
`sacct` to verify that the alignment jobs finished and to generate the final report.

```bash
git clone https://github.com/xyu67/Pseudopipe_rescue_panel.git
cd Pseudopipe_rescue_panel
conda env create -f environment.yml
conda activate genomics_toolkit
```

The [Conda environment](environment.yml) includes Python 3.11, Biopython, tqdm, MMseqs2, FASTA36
(`tfasty36` and `ssearch36`), Wise2 (`genewise`), Foldseek, BEDTools, samtools and wget.

| Additional requirement | What to prepare |
| --- | --- |
| ColabFold | Install ColabFold 1.5.5 with AlphaFold2 weights, or use a cluster installation. |
| GPU | Each folding task uses one GPU. The reference run used NVIDIA A100 GPUs with 40 or 80 GB of memory. |
| Network | The node that generates multiple sequence alignments (MSAs) must reach the public ColabFold server. |
| Disk space | Allow about 30 GB for chr21, including 9 GB for Foldseek databases, or 250 GB for all chromosomes. |

If you install ColabFold yourself, run these commands in its own Python environment. Return to
`genomics_toolkit` before Step 1.

```bash
pip install 'colabfold[alphafold]==1.5.5'
python -m colabfold.download
```

### Step 1. Set the input and output directories

From the repository root, create two directories outside the package. Choose a location that your compute nodes
can access. The examples below use directories next to the repository.

```bash
mkdir -p ../ppr_input ../ppr_output
source bin/env.sh ../ppr_input ../ppr_output
```

Check the paths printed by `env.sh`. **`PPR_DATA`** points to the input directory, **`PPR_OUT`** to the output
directory and **`PPR_HOME`** to the repository. The script also defines the commands used below, such as
`$downloadInputs` and `$runSeed`.

Repeat the `source` command in each new shell after activating Conda. A warning about the CPU partition is
expected until you configure SLURM in Step 3.

### Step 2. Download the chr21 inputs

```bash
$downloadInputs --chr 21 --example
```

The download uses about 10 GB and usually takes 30–90 minutes. Most of that time goes to the Foldseek
databases. The script places the inputs under `$PPR_DATA/data/`.

| Input | Use |
| --- | --- |
| Ensembl 114 human proteome and GRCh38 chromosome FASTAs | Search the soft-masked genome, then realign matches against unmasked DNA. |
| GENCODE v48 and UCSC RepeatMasker | Identify coding regions, repeats and known pseudogenes. |
| PseudoPipe v1 calls and TBLASTN hits | Exclude previously reported loci and identify possible parent proteins. |
| CATH50, PDB, AFDB/Swiss-Prot and UniProt Swiss-Prot | Search for structural matches and annotate the matching proteins. |

The [example bundle](https://github.com/xyu67/Pseudopipe_rescue_panel/releases) supplies the reference proteome,
chr21 annotations and TBLASTN hits, and the results used for comparison in Step 10. If you already have the
archive, unpack it and point the download script to the extracted directory.

```bash
tar xzf example_chr21.tar.gz
$downloadInputs --chr 21 --example --example-from example_chr21
```

**For a comparable run**, keep the default [PseudoPipe v1 calls](data/controls/). The reference run used
these 15,973 calls to exclude previously reported loci. To use your own [PseudoPipe](https://github.com/gersteinlab/PseudoPipe) results, add
`--v1-calls /path/to/pgene.txt` to the download command. Supply the 14-column PseudoPipe table with chromosome
names such as `21` and `X`. Changing the exclusion set changes which candidates can be recovered.

### Step 3. Configure SLURM and ColabFold

Copy the [cluster configuration](config/cluster.env.example) once and edit the copy for your site.

```bash
cp config/cluster.env.example config/cluster.env
nano config/cluster.env
```

Replace the example partitions, GPU constraint and installation path with your cluster’s values.

```bash
PPR_CPU_PARTITION=day
PPR_GPU_PARTITION=gpu
PPR_GPU_CONSTRAINT=a100
CONDA_ENV=genomics_toolkit
COLABFOLD_ROOT=/path/to/colabfold
```

Leave `PPR_GPU_CONSTRAINT` empty if your cluster does not require a GPU model. If your ColabFold installation
uses a different directory layout, set `COLABFOLD_PY` to its Python executable and `COLABFOLD_DATA` to the
directory containing `params/`. Set `WISECONFIGDIR` if Wise2’s `wisecfg` directory is outside the Conda environment.

Reload the settings and check the printed CPU and GPU partitions. Job submission requires `PPR_CPU_PARTITION`.

```bash
source bin/env.sh ../ppr_input ../ppr_output
```

### Step 4. Index the inputs and check the installation

```bash
$processInputs --chr 21
```

This command indexes the FASTA files, builds or reuses the annotation BED files, and checks the software,
databases and input paths. **Continue when the last line reports `0 missing`.** The warning about chr21-only
annotations is expected for this example. If an item is missing, correct its path or install it and repeat this step.

### Step 5. Find candidate regions with MMseqs2 and PseudoPipe stages 0–6

```bash
$runSeed --chr 21
```

This submits two SLURM jobs. MMseqs2 searches chr21 for matches to the human proteome. Once that search
succeeds, PseudoPipe removes matches in protein-coding exons, merges overlapping hits and extends the remaining
regions for realignment.

**Save the second job ID**, labeled `stages 0-6`. You will use it in Step 6. The final line printed by
`$runSeed` includes the next command with the correct ID. On eight CPUs, the chr21 search took about
25–30 minutes, followed by a few minutes for PseudoPipe.

### Step 6. Realign and classify candidates with TFASTY (stages 7–14)

If Step 5 is still running, use its second job ID in place of `123456`. SLURM will wait for that job to succeed.
If both jobs have already succeeded, omit `--after 123456`.

```bash
$runTfasty --chr 21 --after 123456
```

TFASTY aligns each candidate region to its proposed parent protein. PseudoPipe then refines the alignments,
assembles exons and classifies the candidates. The chr21 run typically takes 10–25 minutes.

After the `tfasty_chr21` job finishes, check that every region on both strands was aligned and included in the
final output.

```bash
$runTfasty --check 21
```

**Look for `RESULT: PASS` before continuing.** If the check fails, review
`$PPR_OUT/lane/results/tfasty_check/completeness_chr21.txt` for missing alignments or failed jobs.

### Step 7. Set up the rescue run and filter candidates

```bash
$runRescuePanel init --chromosomes "21"
$runRescuePanel frontend --sbatch
```

Run `init` once per output directory. It copies the scripts into `$PPR_OUT/lane/`, records the chromosome list
and saves checksums of the settings. Later jobs verify these settings before running. For a fresh run, choose
a new output directory in Step 1.

The `frontend` command reads the stage 14 GFF files and keeps candidates with at least 30% sequence identity.
It removes candidates that overlap a PseudoPipe v1 call or a coding sequence (CDS), or have at least half
their length covered by repeats.

**Wait for the filtering job to finish.** Look for `filters passed, tables published` in
`$PPR_OUT/lane/logs/PROGRESS.md`. The two tables below appear in `$PPR_OUT/lane/frontend/results/`.
It is normal for `init` to report these files as missing before filtering finishes.

| File | Which candidates it contains |
| --- | --- |
| `frontend_pass.tsv` | All candidates that pass the filters. Step 10 uses this table for sequence rescue. |
| `poolD.tsv` | Candidates with less than 70% sequence identity. Step 8 evaluates their structures. |

### Step 8. Predict structures and assess the matches

```bash
$runRescuePanel chain 21
$runRescuePanel status
```

The `chain` command groups nearby candidates into loci and schedules the analysis below. Run `status` again
at any time to see recent progress and queued jobs.

1. **Select a parent protein.** The pipeline compares possible parents from MMseqs2 and TBLASTN. It uses
   protein similarity and GeneWise alignments to select a reference protein and reconstruct a peptide for each locus.
2. **Check peptide length before changing parents.** A replacement must produce a peptide at least 30 amino
   acids long and at least half as long as the peptide reconstructed with the original parent.
3. **Check repeatedly selected parents.** If the same gene is proposed as a replacement at three or more
   loci on this chromosome, each replacement also needs at least 90% identity between the peptide and the
   proposed parent protein. If either check fails, the pipeline keeps the original parent at that locus.
4. **Filter peptides for folding.** The pipeline checks peptide length and alignment score and excludes
   matches that appear to come from the parent gene’s own coding sequence.
5. **Predict and compare structures.** ColabFold generates MSAs and runs AlphaFold2 on a GPU. Foldseek
   compares the highest-ranked models with CATH50, PDB and AFDB/Swiss-Prot.
6. **Classify each locus.** The pipeline combines model confidence with the best Foldseek match, then adds
   annotations for known pseudogenes and protein families.

For chr21, generating MSAs took about 2.5–3 hours on the public server. Folding used about two A100 GPU-hours.
When reporting finishes, look for `$PPR_OUT/lane/results/chr21/positives_table.tsv`. It lists **every folded
locus** and marks structural positives in the `positive` column.

### Step 9. Run all chromosomes (optional)

**For the chr21 example, skip to Step 10.** For a genome-wide run, repeat Step 1 with fresh input and output
directories. The example includes chr21-only annotations and hits. Download the full references and convert
the `split*.Out` files from your PseudoPipe v1 TBLASTN search into a genome-wide hit table.

```bash
ALL="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y"
$downloadInputs --all
python3 "$PPR_HOME/ext/helpers/convert_tblastn_hits.py" \
    --blast-dir /path/to/blast_output \
    --out "$PPR_DATA/data/pseudopipe_output/ppipe_exons_hits.bed"
$processInputs --chr "$ALL"
```

For additional annotation labels in the report, add `--with-report-gtfs` to the download command. This downloads
GENCODE v27, GENCODE v43 and Ensembl 114 annotations (about 4.4 GB extra).

After the input check passes, submit the seed search.

```bash
$runSeed --all
```

Replace `123456` with the new stages 0–6 job ID. Up to eight chromosomes can run at once.

```bash
$runTfasty --all --maxc 8 --after 123456
```

When all TFASTY jobs finish, check every chromosome.

```bash
$runTfasty --check all
```

Once all chromosomes pass, initialize the run and submit the filtering job.

```bash
$runRescuePanel init --chromosomes "$ALL"
$runRescuePanel frontend --sbatch
```

Wait for both tables from Step 7 before starting the structural analysis.

```bash
$runRescuePanel chain $ALL
```

MSA jobs run one chromosome at a time to limit requests to the public server. The reference run took about
one week and used 67 A100 GPU-hours.

### Step 10. Generate and check the results

For the **chr21 example**, run the following command after Step 8. The `--compare` option checks your results
against the reference files installed with `--example`.

```bash
$genResults --tag example --chrs "21" --compare
```

For a **genome-wide run**, use the chromosome list from Step 9.

```bash
$genResults --tag genome --chrs "$ALL"
```

If jobs are still running, add `--wait` to either command. The script waits up to 48 hours for all requested
chromosomes. It exits early if the progress log shows `STOP` for a chromosome whose results are missing.
Use `--wait-max` with `--wait` to change the time limit in hours.

## Read the results

Start with **`$PPR_OUT/lane/REPORT_example.md`** for a summary of the chr21 run. The main tables are in
`$PPR_OUT/lane/results/`. The filenames below use the tag `example`.

| File | What to look for |
| --- | --- |
| `example_pgenes.txt` | One row per structural positive, with coordinates, parent protein and match scores. |
| `example_positives.tsv` | Detailed annotations for the structural positives. |
| `seq_rescue_panel1_example.tsv` | Candidates that meet the sequence rescue criteria. |
| `example_funnel.tsv` | Counts at each step, from candidate selection through structural classification. |
| `compare_example_chr21.md` | Each comparison with the chr21 reference and the final verdict. |

**Sequence rescues** have at least 70% sequence identity and 70% coverage, a single exon and at least one
stop codon or frameshift.

**Structural positives** require a model that passes the confidence check and a Foldseek match with an
E-value ≤ 0.001. The best match determines the classification.

- **`STRUCT_RESCUE`** means the 3Di-TM score is at least 0.50.
- **`STRUCT_HIT`** means the 3Di-TM score is below 0.50.

The report also shows whether the match belongs to the parent protein’s family. This annotation does not
affect the classification.

### Expected outputs for chr21

Look for **`VERDICT PASS`** at the end of the comparison. These two runs illustrate how counts can vary.

| Measure | Reference run (September 2026) | Example run (December 9, 2026) |
| --- | ---: | ---: |
| Distinct peptides folded | 127 | 124 |
| Structural positives | 16 | 18 |
| Of those, `STRUCT_RESCUE` | 11 | 11 |
| Sequence rescues | 3 | 3 |

The comparison requires exact counts for the seed search and stages 0–6. It allows ±10% for selected later
counts and checks structural classifications on peptides shared by both runs. TFASTY estimates E-values from
shuffled sequences, and the public MSA databases and AlphaFold2 predictions can vary between runs.

The current package uses deterministic FASTA36 statistics (`-z 3`) when it compares possible parents and
checks for the parent’s own coding sequence. In a comparison on chr21, this changed the selected parent for
2 of 252 loci. The earlier TFASTY realignment in Step 6 still uses shuffled sequences.

You can inspect the [reference results](data/example/chr21_record/) without running the pipeline. To trace a
new run, see `results/RUN_RECORD_example.txt` under `$PPR_OUT/lane/` for the code revision, tool versions
and input checksums.

## References

Please cite [this repository](CITATION.cff) and the original PseudoPipe paper.

Zhang Z, Carriero N, Zheng D, Karro J, Harrison PM, Gerstein M.
[PseudoPipe: an automated pseudogene identification pipeline](https://doi.org/10.1093/bioinformatics/btl116).
*Bioinformatics* 22, 1437–1439 (2006).

The pipeline also uses GENCODE (Pei et al., 2012), MMseqs2 (Steinegger and Söding, 2017), FASTA36 (Pearson),
GeneWise (Birney et al., 2004), ColabFold (Mirdita et al., 2022), AlphaFold2 (Jumper et al., 2021), Foldseek
(van Kempen et al., 2024) and BEDTools (Quinlan and Hall, 2010).
