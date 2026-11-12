# PseudoPipe - installation and usage 

## Introduction 
When you predict pseudogenes using PseudoPipe first time, we suggest you to run PseudoPipe step by step. Here shows an example of using PseudoPipe to predict pseudogenes in humans. 

It is suggested that you run PseudoPipe using an HPC scheduler (like Slurm or PBS). 


## References 
To cite Pseudopipe, please refer to the following publication:
[DOI 10.1093/bioinformatics/btl116](https://doi.org/10.1093/bioinformatics/btl116)

> **Citation**  
> Zhang Z, Carriero N, Zheng D, Karro J, Harrison PM, Gerstein M. *PseudoPipe: an automated pseudogene identification pipeline*. Bioinformatics. 2006 Jun 15;22(12):1437-9.

For more information visit http://www.pseudogene.org/pseudopipe/ and https://www.gersteinlab.org/

## Installation

```bash
conda install -c gersteinlab -c conda-forge -c bioconda pseudopipe
```

That is the whole installation. BLAST+ 2.16, `tfasty35`, bedtools and the
Python dependencies are resolved as conda packages -- nothing is compiled by
hand.

If you do not have conda, install
[Miniconda](https://www.anaconda.com/docs/getting-started/miniconda/main) first:

```bash
curl -O https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
source ~/.bashrc
```

On an HPC cluster conda is often already provided -- try `module avail conda`
or `module load miniconda` before installing your own.

It is usually worth installing into a dedicated environment:

```bash
conda create -n pseudopipe -c gersteinlab -c conda-forge -c bioconda pseudopipe
conda activate pseudopipe
```

**You must activate the environment in every new shell** before running any
step below.

### Check the install

```bash
which ppipe processEnsemblFiles genPgeneResult
tblastn -version
tfasty35 -h 2>&1 | head -2
```

Each should print a path or a version banner.

### Building from the recipe instead

To build locally rather than install from the channel:

```bash
conda install -n base -c conda-forge conda-build
cd PseudoPipe_conda_v2.1
conda build recipe-fasta35/ --override-channels -c conda-forge \
    --output-folder build-out
conda build recipe/ --override-channels \
    -c file://$PWD/build-out -c conda-forge -c bioconda \
    --output-folder build-out
```

`fasta35` must be built first -- `pseudopipe` depends on it, and bioconda's
`fasta3` is the 36.x series, a different aligner version. `--override-channels`
matters: with `defaults` also in the base configuration the solve can take over
an hour.

## Annotation input: a GTF/GFF3 file, or the Ensembl MySQL tables

PseudoPipe needs the exon locations of real protein-coding genes so that it can
mask them out. You may supply that annotation either way, and PseudoPipe chooses
the route from what your input directory holds:

| | `gff/` option | `mysql/` option |
| --- | --- | --- |
| What you provide | one `.gtf`, `.gff3` or `.gff` file, plain or gzipped | the six Ensembl MySQL dump tables |
| Works for | any organism or assembly that has a GTF/GFF3, including non-Ensembl annotations such as CHM13/T2T (CAT/Liftoff) | Ensembl releases that publish MySQL dumps |
| Files to download | one | six |
| Command provided | `extractGffExonLocations` | `extractKPExonLocations` |
| Masks produced | `gff/chr<seq>_exLocs` | `mysql/chr<seq>_exLocs` |

Both routes produce the same kind of exon masks, and given an Ensembl GTF the two
yield the same pseudogene calls.

Put **only one** of the two directories in your input directory. If both `gff/`
and `mysql/` hold an annotation, `processEnsemblFiles` stops rather than guess
which you meant; if neither does, it stops rather than run with no masks.

Steps 2, 3 and 4 below give the commands for each option. Every other step is the
same either way.

## Instructions

### Step 0. Requirements

If you followed the [Installation](#installation) section above, all of the
requirements below are already satisfied -- this list is here as a quick
reference/checklist.

- Unix-like OS (tested on Ubuntu, bash shell)
- Python ≥ 3.9 — conda dependency
- BLAST+ 2.16.x, for `tblastn` and `makeblastdb` — conda dependency (`blast 2.16.*`)
- `tfasty35` from FASTA 35.1.5 — conda dependency (`fasta35`). Note this is
  deliberately **not** bioconda's `fasta3`, which is the 36.x series: a
  different aligner version from the one PseudoPipe's results were produced with.
- bedtools, numpy, matplotlib — conda dependencies, used by the optional QC and
  plotting steps in Step 9
- PseudoPipe itself. Activate the environment (`conda activate <env-name>`)
  before running any step below — everything from here on assumes that.



### Step 1. Prepare Working Directories

 Create an input and output directories and a species directory in the input and output
```bash
mkdir -p ppipe_input/human ppipe_output/human
```

Source the PseudoPipe environment.

```bash
# Usage: source env.sh [input_dir] [output_dir]
source $CONDA_PREFIX/share/pseudopipe/bin/env.sh \
    "$(pwd)/ppipe_input/human" "$(pwd)/ppipe_output/human"
```

A conda install puts the pipeline under `$CONDA_PREFIX/share/pseudopipe/`; that
is where `env.sh` lives. Do not rely on `source env.sh` finding it on `PATH`.

Sourcing it exports `$PSEUDOPIPE_HOME`, which later steps use and which resolves
to that same `$CONDA_PREFIX/share/pseudopipe` directory. The entry points
(`ppipe`, `processEnsemblFiles`, `genPgeneResult`, ...) are thin wrappers in
`$CONDA_PREFIX/bin` and are on `PATH` as soon as the environment is active.
Test that the environment is correctly sourced using: 
```
echo ${outputDir}
``` 
The output should be your output directory path. 

 Note that you might need source it again for each new login shell/session. 

### Step 2. Download ENSEMBL Data

```bash
downloadEnsemblData 
```

1. Follow prompts to select species name (exact match with ensembl species name is required e.g., homo_sapiens)
2. Select Ensembl release: the number of required release number or type "current" for the latest release 
3. Choose the annotation format: `gff` for a single GTF file (the default, press Enter to accept) or `mysql` for the six dump tables

Files will download into the respective species directory: the GTF into `gff/`,
or the dump tables into `mysql/`, plus `dna/` and `pep/` either way.

>#### Fallback: Manual download (for species not listed)
>
>```bash
>cd $inputDir
>mkdir dna pep gff      # option A: one GTF/GFF3 file
>mkdir dna pep mysql    # option B: the six MySQL dump tables
>```
>
>Download DNA files into the dna directory (do not decompress .gz):
>
>* https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.*.fa.gz 
>
>Download peptide file into the pep directory:
>
>* https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz 
>
>**Option A** -- download one GTF into the gff directory (leave it gzipped, or decompress; either works):
>
>* https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.chr.gtf.gz
>
>For a non-Ensembl assembly, put its GTF/GFF3 here instead -- the sequence names
>in the annotation must match those in your DNA FASTA files.
>
>**Option B** -- download the MySQL annotation files into the mysql directory: 
>
>* https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_core_115_38/exon_transcript.txt.gz 
>* https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_core_115_38/exon.txt.gz
>* https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_core_115_38/homo_sapiens_core_115_38.sql.gz
>* https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_core_115_38/seq_region.txt.gz
>* https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_core_115_38/transcript.txt.gz
>* https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_core_115_38/translation.txt.gz


### Step 3. Process ENSEMBL Files


Process files to format genome database for BLAST from your input directory:

```bash
processEnsemblFiles $inputDir
```

This detects which annotation you supplied and reports it: `Extracting Exons
from <your file>` for the `gff/` route, or `Uncompressing Exons` followed by
`Extracting Exons` for the `mysql/` route. It writes the `chr<seq>_exLocs` mask
files and records the mask template in `$inputDir/input.conf`, on the `exons:`
line.

For CAT/Liftoff-style annotations (CHM13/T2T, for instance) whose transcript ids
do not match the peptide FASTA, group exons by gene instead:

```bash
EXTRACT_EXLOC_OPTS=--gene-level processEnsemblFiles $inputDir
```

Check that masked DNA database files exist (dna_rm.fa, .nhr, .nin, .nsq, etc.).


### Step 4. Create output directories and generate BLAST Jobs
Run the main pipeline script:

The fifth argument is the directory holding the exon masks, which depends on the
option you used.

**Option A -- GTF/GFF3 annotation:**

```bash
ppipe "$outputDir" \
      "$inputDir/dna/dna_rm.fa" \
      "$inputDir/dna" \
      "$ProteinQueryFile" \
      "$inputDir/gff" \
      0
```

**Option B -- Ensembl MySQL tables:**

```bash
ppipe "$outputDir" \
      "$inputDir/dna/dna_rm.fa" \
      "$inputDir/dna" \
      "$ProteinQueryFile" \
      "$inputDir/mysql" \
      0
```

Check that the following directories are created inside ppipe_output/human:

- blast
- dna
- pep
- pgenes

Inside blast/, confirm the following files and directories exist:

- "split*" files
- "jobs" file 

- output/
- processed/
- stamps/
- status/

### Step 5. Submit and Run BLAST Jobs
Submit the jobs generated in blast/jobs (using your HPC scheduler).

Wait for completion; .out files will appear in blast/output/.


### Step 6. Process BLAST Output

```bash
cd "${outputDir}/blast/processed"
```

Create job list to process BLAST results:

```bash
echo "cd \$(pwd); python $blastHandler $ProteinQueryFile 'split\d{4}.Out\Z' ../output; touch processed.stamp" > jobs
```

Submit jobs using your scheduler.
There should be files in the processed directory. 



### Step 7. Run PseudoPipe on Minus Strand


```bash
cd "${outputDir}/pgenes/minus"
```

`env.sh` already exports `$ChromosomeFastaTemplate` for your organism (from `input.conf`) --
use it to enumerate chromosomes, and let each job re-source `env.sh` with `PP_STRAND` preset
so `$BlastoutSortedTemplate`, `$ExonMaskTemplate`, `$FastaProgram`, and `$ProteinQueryFile`
all derive automatically:

```bash
prefix="${ChromosomeFastaTemplate%%\%s*}"
suffix="${ChromosomeFastaTemplate##*\%s}"
for f in ${prefix}*${suffix}; do
    chr="${f#$prefix}"
    chr="${chr%$suffix}"

    echo "cd $outputDir/pgenes/minus; export PP_STRAND=M; source $PSEUDOPIPE_HOME/bin/env.sh $inputDir $outputDir; touch stamp/${chr}.Start; python \$pseudopipe ${chr} > log/${chr}.log 2>&1; touch stamp/${chr}.Stop" >> jobs
done
```

Submit jobs.

You should see the following directories on success:

* pgenes
* pexons
* polya
* step_3
* gff 

(Check log and .out files if errors occur) 

### Step 8. Run PseudoPipe on Plus Strand

```bash
cd "${outputDir}/pgenes/plus"
```

```bash
prefix="${ChromosomeFastaTemplate%%\%s*}"
suffix="${ChromosomeFastaTemplate##*\%s}"
for f in ${prefix}*${suffix}; do
    chr="${f#$prefix}"
    chr="${chr%$suffix}"

    echo "cd $outputDir/pgenes/plus; export PP_STRAND=P; source $PSEUDOPIPE_HOME/bin/env.sh $inputDir $outputDir; touch stamp/${chr}.Start; python \$pseudopipe ${chr} > log/${chr}.log 2>&1; touch stamp/${chr}.Stop" >> jobs
done
```

Submit jobs.

You should see the following directories on success:

* pgenes
* pexons
* polya
* step_3
* gff 

(Check log and .out files if errors occur) 

### Step 9. Generate Final Results

See [GTF.md](GTF.md) for details on each output file's format and how classification levels
and IDs are assigned.

**Generate pseudogene annotation file:**

```bash
genPgeneResult \
$outputDir \
Homo_sapiens_3.0.pgene.txt
```

**Generate pseudogene alignment file:**

```bash
genFullAln \
$outputDir \
Homo_sapiens_3.0.pgene.align.gz
```

**Generate exon annotation file:**

```bash
genPgeneResultExon \
$outputDir \
Homo_sapiens_3.0.pexon.txt
```

**Generate PseudoPipe Internal IDs:**

```bash
# Usage: genPseudoIds [output_dir] [outfile_name]
genPseudoIds \
$outputDir \
Homo_sapiens_internal_id
```

**Generate final GTF file:**

PseudoPipe Internal IDs need to be generated (in the step above) before the GTF file can be generated.

Download the GENCODE GTF annotation file at https://ftp.ebi.ac.uk/pub/databases/gencode

For this example the Human release 49 was used https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.annotation.gtf.gz

Decompress it into `$outputDir`:

```bash
gunzip -k -c gencode.v49.annotation.gtf.gz > $outputDir/gencode.v49.annotation.gtf
```

```bash
# Usage: genPseudoGtf --outdir [output_dir] --gencode [gencode_gtf] --pghum_file [internal_id_tsv] [--outfile_prefix name]
# --outfile_prefix is optional (default "ppipe_final_output"); output is written to
# [output_dir]/[outfile_prefix].gtf
genPseudoGtf \
--outdir $outputDir \
--gencode $outputDir/gencode.v49.annotation.gtf \
--pghum_file $outputDir/Homo_sapiens_internal_id.tsv \
--outfile_prefix Homo_sapiens_3.0
```

**(Optional) Map PseudoPipe internal IDs to GENCODE gene IDs:**

```bash
genIdMappings \
--outdir $outputDir \
--pgene_txt $outputDir/Homo_sapiens_3.0.pgene.txt \
--gencode $outputDir/gencode.v49.annotation.gtf
```

**(Optional QC) Confirm no PseudoPipe pseudogene overlaps a GENCODE protein-coding exon**
(this should report 0 overlaps):

```bash
ppipeExonIntercect \
--ppipe-gtf $outputDir/Homo_sapiens_3.0.gtf \
--gencode-gtf $outputDir/gencode.v49.annotation.gtf \
--outdir $outputDir
```


