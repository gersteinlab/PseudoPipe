# PseudoPipe rescue panel

## Introduction

`Pseudopipe_rescue_panel` detects human pseudogene candidates at **marginal loci**, genomic regions
that exhibit pseudogene signatures but fall outside PseudoPipe v2’s standard call set. PseudoPipe’s
homology cutoffs (≥40% amino acid identity and E-value ≤10⁻¹⁰) can exclude divergent or fragmented matches.

Protein folds often change more slowly than amino acid sequences. In the “twilight zone” of roughly
20–35% identity, sequence alignments alone are poor predictors of shared structure
([Rost, 1999](https://doi.org/10.1093/protein/12.2.85) and
[Sahakyan et al., 2026](https://doi.org/10.1002/pro.70397)).
We simulated pseudogene decay in the absence of purifying selection to maintain protein function,
and found some predicted folds of pseudogene candidate loci remained recognizable even below 40% sequence identity to the parent protein.

The structural rescue panel uses AlphaFold2 to model peptides reconstructed from marginal loci.
It flags a locus as a pseudogene candidate when the model passes the confidence check and Foldseek
finds a significant match. This pipeline extends genome-wide pseudogene detection to loci whose protein-coding
ancestry is difficult to establish from sequence homology alone.

## Contents

- [Introduction](#introduction)
- [Run the whole genome](#run-the-whole-genome)
- [Where to find the results](#where-to-find-the-results)
- [Chromosome 21 quick test](#chromosome-21-quick-test)
- [References](#references)

## Run the whole genome

Follow Steps 0–10 to analyze **chromosomes 1–22, X and Y**. To check your installation first, run the
[chromosome 21 quick test](#chromosome-21-quick-test), which repeats the same steps for one chromosome.
The **reference run** is the genome-wide run of September 2026 that produced the counts in Step 10.

The commands below use the scripts in [bin/](bin/). The [core/](core/) directory contains the analysis code,
[ext/](ext/) contains the SLURM jobs and helpers, and [config/](config/) contains the settings. Steps 5–8 submit
SLURM jobs and Steps 9–10 run in your shell; each step says what to wait for before the next one.

### Step 0. Install the software

#### Create the pipeline environment

```bash
git clone https://github.com/gersteinlab/PseudoPipe.git
cd PseudoPipe/PseudoPipe_rescue_panel
conda env create -n pseudopipe_rescue -f environment.yml
conda activate pseudopipe_rescue
```

These are all 12 direct dependencies in [environment.yml](environment.yml), from `conda-forge` and `bioconda`.

| Purpose | Conda packages |
| --- | --- |
| Python and data processing | `python=3.11`, `biopython=1.85`, `tqdm=4.67`, `numpy=2.1`, `pandas=2.2` |
| Sequence searches and alignments | `mmseqs2=15.6f452`, `fasta3=36.3.8` (FASTA36 tools `tfasty36` and `ssearch36`), `wise2=2.4.1` (`genewise`) |
| Structure searches | `foldseek=9.427df8a` |
| Genomic intervals and FASTA indexing | `bedtools=2.31.0`, `samtools=1.18` |
| Downloads | `wget` (version unspecified) |

#### Set up ColabFold

Step 8 uses [ColabFold 1.5.5](https://github.com/sokrypton/ColabFold/tree/v1.5.5) for multiple sequence
alignments (MSAs) and AlphaFold2-ptm predictions. ColabFold has its own Python environment, separate from
`pseudopipe_rescue`, because their Biopython and NumPy versions differ. Jobs call ColabFold’s Python executable
directly, so you do not activate its environment for a run.

**Use your cluster’s ColabFold 1.5.5 if it has one.** The reference runs used the SBGrid installation on
Yale’s McCleary cluster, which already includes the AlphaFold2 weights. Nothing needs installing; Step 1 points
the pipeline to it.

**Otherwise, install your own copy in three steps.** This route was not used for the reference runs, but it
installs the [same ColabFold revision](https://github.com/sokrypton/ColabFold/tree/1648d2335943f9a483b6a803ebaea3e76162c788)
as the SBGrid installation.

**1. Create the environment** on shared storage, from a node with access to Conda, GitHub, PyPI and
`storage.googleapis.com`. Continue when `pip check` reports no broken requirements.

```bash
conda create -n colabfold -c conda-forge python=3.10 pip -y
conda activate colabfold
python -m pip install --find-links https://storage.googleapis.com/jax-releases/jax_cuda_releases.html \
    'colabfold[alphafold] @ git+https://github.com/sokrypton/ColabFold.git@1648d2335943f9a483b6a803ebaea3e76162c788' \
    'jax[cuda12_pip]==0.4.28' 'tensorflow-cpu==2.16.1' 'numpy==1.26.4' 'biopython==1.82' \
    'chex==0.1.86' 'flax==0.8.3' 'optax==0.2.2' 'orbax-checkpoint==0.5.11' 'tensorstore==0.1.59'
python -m pip check
```

**2. Download the AlphaFold2 weights** (the
[`alphafold2_ptm` parameters](https://github.com/sokrypton/ColabFold/blob/v1.5.5/colabfold/download.py))
into the same environment with the block below.

**3. Save the two paths** the block prints, the Python executable (`COLABFOLD_PY`) and the folder that holds
`params/` (`COLABFOLD_DATA`), for [Step 1](#step-1-configure-slurm-and-colabfold). The last line returns you to
`pseudopipe_rescue`.

```bash
python - <<'PY'
import sys
from pathlib import Path
from colabfold.download import download_alphafold_params

data = Path(sys.prefix) / "share" / "colabfold"
download_alphafold_params("alphafold2_ptm", data)
print(f"COLABFOLD_PY={sys.executable}")
print(f"COLABFOLD_DATA={data}")
PY
conda activate pseudopipe_rescue
```

### Step 1. Configure SLURM and ColabFold

Pipeline jobs use the **cluster settings** in `config/cluster.env`. From `PseudoPipe/PseudoPipe_rescue_panel/`, run the commands below to **create the file from [the example](config/cluster.env.example) if needed and open it in `nano`**. Use the table below to set your SLURM partitions and ColabFold paths. Change only the value after `=` in each `NAME=value` line, review any optional settings such as your SLURM account, and save the file.

```bash
test -f config/cluster.env || cp config/cluster.env.example config/cluster.env
nano config/cluster.env
```

| Setting in `config/cluster.env` | Example | What to enter |
| --- | --- | --- |
| `CPU_PARTITION` | `day` | Partition for every CPU job; it must accept jobs of 24 hours. |
| `GPU_PARTITION` | `gpu` | Partition for the AlphaFold2 jobs. |
| `GPU_CONSTRAINT` | `a100` | Enter the SLURM constraint for your GPU model. Each fold job looks for it in the GPU name, ignoring case. Leave it empty to allow any GPU or if the constraint does not appear in the GPU name. The reference run used only A100 GPUs. The call cutoffs were calibrated on those folds, so other GPU models may slightly change calls near a cutoff. |
| `COLABFOLD_ROOT` | `/path/to/colabfold/1.5.5` | Your cluster's ColabFold 1.5.5: the folder that contains `colabfold-conda/` and `colabfold/`. |
| `COLABFOLD_PY`, `COLABFOLD_DATA` | — | For your own copy or another layout, the two paths printed in Step 0; leave `COLABFOLD_ROOT` empty. |
| `ENV_SETUP` | `/path/to/conda/etc/profile.d/conda.sh` | Only if your cluster has no `module load miniconda`: the script that lets jobs activate Conda. |

### Step 2. Define the working directory and analysis scope

Next, we choose where to store the run’s inputs, intermediate files and results (`RUN_DIR`) and which chromosomes
to analyze (`CHROMS`).

Run the commands below from the package folder, `PseudoPipe/PseudoPipe_rescue_panel/`.

- **To use the default run folder**, leave the first line unchanged. `$PWD` is the full path to your current
  working directory, so the run folder will be `/path/to/PseudoPipe/PseudoPipe_rescue_panel/runs/genome/`.
- **To use another disk**, replace `$PWD/runs/genome` in the `RUN_DIR` line below with a full path without spaces.
  Make sure the compute nodes can access the folder and the disk has enough free space for the run.

For a genome-wide run, keep the `CHROMS` list below (chromosomes 1–22, X and Y).

```bash
RUN_DIR="$PWD/runs/genome"     # the run folder; input/, output/ and results/ go here
source bin/env.sh "$RUN_DIR"   # creates or reuses the run folder; loads the settings and commands
CHROMS="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y"
```

Check that [env.sh](bin/env.sh) prints your run folder and, on its last line, your partitions and ColabFold Python.
In each new terminal, run `conda activate pseudopipe_rescue` and repeat these three lines before you continue.

### Step 3. Download the inputs

This step downloads the public references (Ensembl, GENCODE, RepeatMasker, UniProt and the Foldseek databases) and
two files from a [PseudoPipe](https://github.com/gersteinlab/PseudoPipe/tree/main/PseudoPipe2.0) run on GRCh38 that
the repository provides ([sources](data/README.md)): the 15,973 PseudoPipe pseudogene calls, which Step 7 uses to remove known pseudogenes, and
the raw TBLASTN hits (about 390 MB), which suggest more parent proteins in Step 8. Run it on a node with internet
access and about 20 GB of memory.

```bash
"$downloadInputs" --chr "$CHROMS" --with-report-gtfs
wget -qO- https://github.com/xyu67/Pseudopipe_rescue_panel/releases/download/v1.0-rc1/ppipe_exons_hits.GRCh38.bed.gz \
    | gunzip > "$RUN_DIR/input/pseudopipe/ppipe_exons_hits.bed"
```

Continue when the first command ends with `[download] done` (`NOTE` lines are expected) and the second finishes
without an error. The first command skips files that are already present, so you can rerun it after an interruption.

**To use your own PseudoPipe v2 results**, run the two commands below instead of the downloads above. Replace the example paths with the paths to your final pseudogene calls and raw TBLASTN output folder.

```bash
"$downloadInputs" --chr "$CHROMS" --with-report-gtfs --v1-calls /path/to/your.pgene.txt
python3 ext/helpers/convert_tblastn_hits.py --blast-dir /path/to/ppipe_output/blast/output \
    --out "$RUN_DIR/input/pseudopipe/ppipe_exons_hits.bed"
```

### Step 4. Check the installation

This step indexes the inputs and checks the software, databases and input files. Continue when the last line reports
`0 missing` and no warnings remain; most lines name their fix.

```bash
"$processInputs" --chr "$CHROMS"
```

The next block checks that ColabFold starts and finds all five AlphaFold2 weight files. Continue when it prints
`ColabFold 1.5.5` and `Found all five AlphaFold2-ptm parameter files`.

```bash
"$COLABFOLD_PY" -m colabfold.batch --help > /dev/null
"$COLABFOLD_PY" - <<'PY'
import os
from importlib.metadata import version
from pathlib import Path

params = Path(os.environ["COLABFOLD_DATA"]) / "params"
print("ColabFold", version("colabfold"))
if not (params / "download_finished.txt").is_file():
    raise SystemExit("ColabFold cannot confirm the weight download. Repeat Step 0 for the weights.")
for i in range(1, 6):
    with (params / f"params_model_{i}_ptm.npz").open("rb") as weights:
        if not weights.read(1):
            raise SystemExit(f"Empty weights file: {weights.name}")
print("Found all five AlphaFold2-ptm parameter files")
PY
```

The last block checks that a CPU node can reach the [public ColabFold server](https://github.com/sokrypton/ColabFold/tree/v1.5.5#faq),
which builds the MSAs in Step 8 and receives the peptide sequences; this test sends none. Any status code, even `404`,
means that the server is reachable; for an error, ask your administrator about outbound HTTPS to `api.colabfold.com`.

```bash
srun --partition="$CPU_PARTITION" ${ACCOUNT:+--account="$ACCOUNT"} ${QOS:+--qos="$QOS"} --ntasks=1 --time=00:02:00 \
    "$COLABFOLD_PY" -c '
import requests
from colabfold.utils import DEFAULT_API_SERVER
response = requests.get(DEFAULT_API_SERVER, timeout=15, allow_redirects=False)
print(DEFAULT_API_SERVER, response.status_code)
'
```

### Step 5. Search the genome with MMseqs2

This step searches each chromosome with every protein in the
[Ensembl release 114 human proteome](https://ftp.ensembl.org/pub/release-114/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz).
When all searches have succeeded, a second job removes matches in protein-coding exons, merges overlapping matches
and extends each region for realignment.

**Monitor job progress** by running `"$runRescuePanel" status` at any time from this step onward. It lists queued and running jobs. Starting from Step 7, it also displays the latest progress messages.

```bash
"$runSeed" --chr "$CHROMS"
```

### Step 6. Realign each region with TFASTY

TFASTY realigns each region to its parent protein and assembles one candidate per region. The pipeline processes
up to eight chromosomes at a time. The long time limits allow for the titin region on chromosome 2.

**You can submit Step 6 immediately after submitting Step 5.** The first command retrieves the ID of the job
that merges and extends matches in Step 5. In the second command, `--after "$SEED_JOB"` tells SLURM to start
realignment only after that job succeeds. If Step 5 has already finished successfully, run only the second
command and omit `--after "$SEED_JOB"`.

```bash
SEED_JOB=$(grep -o 'STAGES_0_6=[0-9]*' "$RUN_DIR/output/seed/logs/_jobids.txt" | tail -1 | cut -d= -f2)
"$runTfasty" --chr "$CHROMS" --after "$SEED_JOB" --maxc 8 --task-time 16:00:00 --orch-time 23:59:00
```

When `"$runRescuePanel" status` no longer lists any `tfasty_chr` jobs, run the command below to check that
every alignment was merged. **Continue to Step 7 when you see `[tfasty] CHECK PASS`.**

```bash
"$runTfasty" --check "$CHROMS"
```

### Step 7. Filter the candidates

The first command creates `$RUN_DIR/output/rescue/` and copies the scripts and settings needed for Steps 7–9 into this folder. The filter tables appear as `[MISSING]` at this stage because the next job generates them. The second command submits a SLURM job to identify **marginal candidates**. It removes candidates that overlap a PseudoPipe call or a protein-coding sequence, or whose genomic regions are at least 50% covered by repeats. Of the remaining candidates, those with **< 70% amino acid identity** to the parent protein proceed to structural evaluation in Step 8, while those with **≥ 70% identity** proceed to sequence-based evaluation in Step 10.

```bash
"$runRescuePanel" init --chromosomes "$CHROMS"
"$runRescuePanel" frontend --sbatch
```

Wait for `filters passed, tables published` in the `status` output, usually after a few minutes; if the job ends
without it, read `$RUN_DIR/output/rescue/logs/frontend_<job ID>.log`.

**Keep the pipeline code and settings unchanged during the run.** Step 8 stops if it detects changes to the files recorded in Step 7.

### Step 8. Predict structures and assign calls

For each chromosome, `chain` merges overlapping candidates into loci and submits a series of SLURM jobs that run
automatically in sequence. These jobs select a parent template protein for each locus, reconstruct the locus’s
peptide, filter the peptides for folding, build MSAs on the public ColabFold server, predict structures with
AlphaFold2, search for similar structures with Foldseek and assign structure calls.

**Leave `$CHROMS` unquoted** so the shell passes each chromosome to `chain` as a separate argument.

```bash
"$runRescuePanel" chain $CHROMS
```

The command ends with `[chain] follow with: runRescuePanel.sh status`. MSA jobs run one chromosome at a time to limit
requests to the public server, so they take much of the run time; the reference run took about one week and used
67 A100 GPU-hours.

### Step 9. Wait for every chromosome

The loop lists chromosomes that have not yet produced their final table, `positives_table.tsv`. The `grep` command
displays any `STOP` messages. **Continue to Step 10 when the loop prints nothing and all errors have been resolved.**

```bash
"$runRescuePanel" status
for c in $CHROMS; do test -s "$RUN_DIR/output/rescue/chr$c/positives_table.tsv" || echo "Waiting for chr$c"; done
grep -F '**STOP**' "$RUN_DIR/output/rescue/logs/PROGRESS.md"
```

**Troubleshooting**

- **A `STOP` message appears.** Check the log file indicated in the message.
- **A chromosome remains unfinished, but no `rescue_` jobs are running or queued.** Check `select_chr<N>_*.log`,
  `filter_chr<N>_*.log` and `gates_chr<N>.log` in `$RUN_DIR/output/rescue/logs/`.
- **`fold batch does NOT reconcile`.** Run `"$runRescuePanel" refold <N>` to rerun incomplete folding batches for chromosome `<N>`.

### Step 10. Collect the results

This step combines the **structure calls** from Step 8 across all chromosomes and applies the **sequence rescue rule**
to candidates with ≥70% amino acid identity to their parent proteins. It writes both sets of results and the run
report, `REPORT_genome.md`, to `$RUN_DIR/results/`.

To start this step before the last chromosome finishes, add `--wait --wait-max 192` and run the command in a
session that stays open, such as `tmux`.

```bash
"$genResults" --tag genome --chrs "$CHROMS"
```

Check the report for 24 completed chromosomes and no `STOP` lines. See [Where to find the results](#where-to-find-the-results).

Expect about 670 structure calls and 300 sequence rescues; the reference run reported 670 and 298. Counts differ by a
few percent between identical runs, because TFASTY estimates E-values from shuffled sequences, and further with newer
releases of the Ensembl proteome, the Foldseek and MSA databases, other PseudoPipe files or other GPU models.

## Where to find the results

Everything a run reads and writes is in its run folder, `$RUN_DIR` from Step 2. **The results are in
`$RUN_DIR/results/`**; start with the run report, `REPORT_genome.md`. The other folders hold the inputs and the
intermediate files of each step.

```text
$RUN_DIR/                     the run folder from Step 2, by default runs/genome/
├── input/                    references and PseudoPipe files (Step 3)
├── output/                   intermediate files and job logs
│   ├── seed/                 MMseqs2 search (Step 5)
│   ├── tfasty/               TFASTY realignment and its checks (Step 6)
│   └── rescue/               filter and structure steps (Steps 7–9)
│       ├── logs/PROGRESS.md  progress messages and STOP lines
│       ├── frontend/         filter tables (Step 7)
│       └── chr<N>/           one folder per chromosome, ending with positives_table.tsv
└── results/                  final tables and run report (Step 10)
```

| File in `$RUN_DIR/results/` | What it contains |
| --- | --- |
| `REPORT_genome.md` | Run summary: STOP lines, counts per chromosome, run times and GPU models. |
| `genome_pgenes.txt` | One row per structure call, with coordinates, parent protein and match scores. |
| `genome_positives.tsv` | Detailed annotations for the same structure calls. |
| `seq_rescue_panel1_genome.tsv` | One row per sequence rescue. Each is a single-exon candidate with ≥70% parent coverage, ≥70% identity and a premature stop codon or frameshift. |
| `genome_objects.tsv` | Every locus, including those removed before folding. |
| `genome_funnel.tsv` | Counts per chromosome, from low-identity candidates to structure calls. |
| `RUN_RECORD_genome.txt` | Code revision, tool versions and input checksums. |

Each folded locus gets one of four labels in the `CALL` column. A model passes the confidence check if at least 15% of
its residues have pLDDT > 70 or at least 50 consecutive residues do; the E-value is that of the best Foldseek match
across the three databases.

| `CALL` | Structure call | Meaning |
| --- | :---: | --- |
| `STRUCT_RESCUE` | yes | The model passes, and the best match has E ≤ 0.001 and a 3Di-TM score ≥ 0.50. |
| `STRUCT_HIT` | yes | The model passes, and the best match has E ≤ 0.001 and a 3Di-TM score < 0.50. |
| `FOLDABLE_NO_HIT` | no | The model passes, but no match has E ≤ 0.001. |
| `DISORDERED` | no | The model fails the confidence check, whatever its matches. |

## Chromosome 21 quick test

This smaller run checks your installation against the [chr21 reference run](data/example/chr21_record/). Follow
Steps 1–10 with the changes below; the test still needs SLURM, the public MSA server and a GPU.

**Step 2.** Use a separate run folder and chromosome 21 only.

```bash
RUN_DIR="$PWD/runs/chr21"
source bin/env.sh "$RUN_DIR"
CHROMS="21"
```

**Step 3.** Replace both download commands with this one. `--example` installs the
[example bundle](data/README.md#chr21-example-bundle): the chr21 annotations and PseudoPipe hits, the reference run's
proteome and its chr21 results. The download uses about 10 GB and takes 30–90 minutes.

```bash
"$downloadInputs" --chr "$CHROMS" --example
```

**Step 4.** A warning that the annotation files are chr21 slices is expected.

**Steps 5–9.** Run them as written. The search and realignment take about one hour, the MSAs from 11 minutes to a few
hours, depending on the server's load, and folding about two A100 GPU-hours.

**Step 10.** Use the tag `example` and compare the run with the reference run. Continue when the terminal prints
`VERDICT PASS`; `$RUN_DIR/results/compare_example_chr21.md` lists each check. The comparison requires exact counts up
to stages 0–6 and allows ±10% for selected later counts, because TFASTY E-values and the public MSA databases vary between runs.

```bash
"$genResults" --tag example --chrs "$CHROMS" --compare
```

## References

Please cite [this repository](CITATION.cff) and the original PseudoPipe paper.

Zhang Z, Carriero N, Zheng D, Karro J, Harrison PM, Gerstein M.
[PseudoPipe: an automated pseudogene identification pipeline](https://doi.org/10.1093/bioinformatics/btl116).
*Bioinformatics* 22, 1437–1439 (2006).

The pipeline also uses GENCODE (Pei et al., 2012), MMseqs2 (Steinegger and Söding, 2017), FASTA36 (Pearson),
GeneWise (Birney et al., 2004), ColabFold (Mirdita et al., 2022), AlphaFold2 (Jumper et al., 2021), Foldseek
(van Kempen et al., 2024) and BEDTools (Quinlan and Hall, 2010).
