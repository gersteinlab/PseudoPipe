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

## Annotation input: a GTF/GFF3 file, or the Ensembl MySQL tables

PseudoPipe needs the exon locations of real protein-coding genes so that it can
mask them out. You may supply that annotation either way, and PseudoPipe chooses
the route from what your input directory holds:

| | `gff/` option | `mysql/` option |
| --- | --- | --- |
| What you provide | one `.gtf`, `.gff3` or `.gff` file, plain or gzipped | the six Ensembl MySQL dump tables |
| Works for | any organism or assembly that has a GTF/GFF3, including non-Ensembl annotations such as CHM13/T2T (CAT/Liftoff) | Ensembl releases that publish MySQL dumps |
| Files to download | one | six |
| Extractor used | `core/extractGffExonLocations.py` | `core/extractKPExonLocations-April2025.py` |
| Masks produced | `gff/chr<seq>_exLocs` | `mysql/chr<seq>_exLocs` |

Both routes produce the same kind of exon masks, and given an Ensembl GTF the two
yield the same pseudogene calls.

Put **only one** of the two directories in your input directory. If both `gff/`
and `mysql/` hold an annotation, `processEnsemblFiles` stops rather than guess
which you meant; if neither does, it stops rather than run with no masks.

Steps 2, 4 and 5 below give the commands for each option. Every other step is the
same either way.

## Instructions

### Step 0. Requirements

These tools are **not** bundled with the repository; install them and make sure
each is on your `PATH` before running any step. `bin/env.sh` resolves them from
`PATH` (it will also use a `dependencies/` tree if you choose to install one
beside the pipeline).

- Unix-like OS (tested on Ubuntu, bash shell)
- Python ≥ 3.9
- BLAST+ 2.16.x, providing `tblastn` and `makeblastdb`
  ([NCBI BLAST download page](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/)).
  The published call sets were produced with 2.16.
- FASTA 35.1.5, providing `tfasty35`
  ([FASTA download page](https://fasta.bioch.virginia.edu/wrpearson/fasta/fasta33-35/)).
  Note this is **not** the 36.x series that most package managers ship: 36 installs
  `tfasty36`, a different aligner version.
- `bedtools` — only for the optional QC step in Step 10 (`ppipeExonIntercect`)
- Python `numpy` and `matplotlib` — only for `ext/plot_overlap.py`

If you would rather not install these by hand, `PseudoPipe_conda_v2.1` packages
the pipeline and all of the above as conda dependencies.

- PseudoPipe 
```bash
git clone https://github.com/gersteinlab/PseudoPipe

cd PseudoPipe
```

```bash
cd PseudoPipe2.0
```



### Step 1. Prepare Working Directories

 Create an input and output directories and a species directory in the input and output
```bash
mkdir -p ppipe_input/human ppipe_output/human
```

Source the PseudoPipe environment.

```bash 
# Usage: source env.sh [input_dir] [output_dir]
source pathTo/PseudoPipe/PseudoPipe2.0/bin/env.sh pathTo/ppipe_input/human pathTo/ppipe_output/human
```
Test that the environment is correctly sourced using: 
```
echo ${outputDir}
``` 
The output should be your output directory path. 

 Note that you might need source it again for each new login shell/session. 

### Step 2. Download ENSEMBL Data

```bash
$downloadEnsemblData 
```

1. Follow prompts to select species name (exact match with ensembl species name is required e.g., homo_sapiens)
2. Select Ensembl release: the number of required release number or type "current" for the latest release 
3. Choose the annotation format: `gff` for a single GTF file (the default, press Enter to accept) or `mysql` for the six dump tables

Files will download into the respective species directory: the GTF into `gff/`,
or the dump tables into `mysql/`, plus `dna/` and `pep/` either way.

>#### Fallback: Manual download (for species not listed)
>
>Create the directories, with **either** `gff` or `mysql` -- not both:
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

### Step 3. Set paths to downloaded data 

Set the paths to the chromosome and pep files, then source env.sh again. 

Open and edit env.sh
```bash
nano $PSEUDOPIPE_HOME/bin/env.sh
```

Change the following 2 paths 
```bash
# Downloaded data configuration 
export ChromosomeFastaTemplate=${inputDir}/dna/Homo_sapiens.GRCh38.dna.chromosome.%s.fa # Change this 
export ProteinQueryFile=${inputDir}/pep/Homo_sapiens.GRCh38.pep.all.fa # Change this 
```
Source again
```bash 
# Usage: source env.sh [input_dir] [output_dir]
source pathTo/PseudoPipe/PseudoPipe2.0/bin/env.sh pathTo/ppipe_input/human pathTo/ppipe_output/human
```

### Step 4. Process ENSEMBL Files


Process files to format genome database for BLAST from your input directory:

```bash
$processEnsemblFiles $inputDir
```

This detects which annotation you supplied and reports it: `Extracting Exons
from <your file>` for the `gff/` route, or `Uncompressing Exons` followed by
`Extracting Exons` for the `mysql/` route. It writes the `chr<seq>_exLocs` mask
files and records the mask template in `$inputDir/<input dir name>.conf`, on the
`exons:` line.

For CAT/Liftoff-style annotations (CHM13/T2T, for instance) whose transcript ids
do not match the peptide FASTA, group exons by gene instead:

```bash
EXTRACT_EXLOC_OPTS=--gene-level $processEnsemblFiles $inputDir
```

Check that masked DNA database files exist in the dna directory (dna_rm.fa, .nhr, .nin, .nsq, etc.).
If missing, create BLAST database manually:

```bash
makeblastdb -in dna_rm.fa -dbtype nucl -out dna_rm -parse_seqids -blastdb_version 5 
```


### Step 5. Create output directories and generate BLAST Jobs
Run the main pipeline script:

This creates the output tree and writes the BLAST job list. Arguments 3 and 5
(the DNA and exon-mask paths) are accepted for backward compatibility with the
legacy invocation but are **not** read by this script -- the per-chromosome
templates come from `$ChromosomeFastaTemplate` and `$ExonMaskTemplate`, which
`env.sh` derives from the `.conf` file Step 4 wrote. Pass them as shown so the
command remains valid for the legacy driver.

**Option A -- GTF/GFF3 annotation:**

```bash
$ppipe \
   "$outputDir" \
   "$inputDir/dna/dna_rm.fa" \
   "$inputDir/dna/*.dna.chromosome.%s.fa" \
   "$inputDir/pep/*.pep.all.fa" \
   "$inputDir/gff/chr%s_exLocs" \
   0
```

If your assembly's sequence names already begin with `chr` (CHM13/T2T, for
instance), Step 4 records `gff/%s_exLocs` rather than `gff/chr%s_exLocs`, so the
mask lookup does not become `chrchr1_exLocs`. `env.sh` picks this up from the
`.conf` file automatically; check the `exons:` line there if a later step cannot
find its masks.

**Option B -- Ensembl MySQL tables:**

```bash
$ppipe \
   "$outputDir" \
   "$inputDir/dna/dna_rm.fa" \
   "$inputDir/dna/*.dna.chromosome.%s.fa" \
   "$inputDir/pep/*.pep.all.fa" \
   "$inputDir/mysql/chr%s_exLocs" \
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

### Step 6. Submit and Run BLAST Jobs
Submit the jobs generated in blast/jobs (using your HPC scheduler).

Wait for completion; .out files will appear in blast/output/.


### Step 7. Process BLAST Output

```bash
cd "${outputDir}/blast/processed"
```

Create job list to process BLAST results:

```bash

echo "cd $(pwd); $blastHandler "$inputDir/pep/*.pep.all.fa" 'split\d{4}.Out\Z' ../output; touch processed.stamp" > jobs

```

Submit jobs using your scheduler.
There should be files in the processed directory. 



### Step 8. Run PseudoPipe on Minus Strand


```bash
cd "${outputDir}/pgenes/minus"
```

```bash
export PP_STRAND=M

ms=$(cd ../../blast/processed && for f in *_M_blastHits.sorted; do echo ${f/_M_blastHits.sorted/}; done)

while read -r c; do
    echo "cd $(pwd); export PP_STRAND=M; source $PSEUDOPIPE_HOME/bin/env.sh $inputDir $outputDir; touch stamp/$c.Start; python3 $PSEUDOPIPE_HOME/core/runScripts.py $c > log/$c.log 2>&1; touch stamp/$c.Stop" >> jobs
done <<< "$ms"
```

Submit jobs.

You should see the following directories on success:

* pgenes
* pexons
* polya
* step_3
* gff 

(Check log and .out files if errors occur) 

### Step 9. Run PseudoPipe on Plus Strand

```bash
cd "${outputDir}/pgenes/plus"
```

```bash
export PP_STRAND=P


ms=$(cd ../../blast/processed && for f in *_P_blastHits.sorted; do echo ${f/_P_blastHits.sorted/}; done)

while read -r c; do
    echo "cd $(pwd); export PP_STRAND=P; source $PSEUDOPIPE_HOME/bin/env.sh $inputDir $outputDir; touch stamp/$c.Start; python3 $PSEUDOPIPE_HOME/core/runScripts.py $c > log/$c.log 2>&1; touch stamp/$c.Stop" >> jobs
done <<< "$ms"
```

Submit jobs.

You should see the following directories on success:

* pgenes
* pexons
* polya
* step_3
* gff 

(Check log and .out files if errors occur) 

### Step 10. Generate Final Results

Read more about output files at: https://github.com/gersteinlab/PseudoPipe/blob/main/PseudoPipe2.0/GTF.md 


**Generate pseudogene annotation file:**

```bash
$genPgeneResult \
$outputDir \
Homo_sapiens_3.0.pgene.txt
```



**Generate pseudogene alignment file:**

```bash
$genFullAln \
$outputDir \
Homo_sapiens_3.0.pgene.align.gz
```

**Generate exon annotation file:**

```bash
$genPgeneResultExon \
$outputDir \
Homo_sapiens_3.0.pexon.txt
```

**Generate PseudoPipe Internal IDs:**

```bash
# Usage: $genPseudoIds [output_dir] [outfile_name]
$genPseudoIds \
$outputDir \
Homo_sapiens_internal_id
```

**Generate final GTF file:**

PseudoPipe Internal IDs need to be generated (in the step above) before the GTF file can be generated 

Download the GENCODE GTF annotation file at https://ftp.ebi.ac.uk/pub/databases/gencode

For this example the Human release 49 was used https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.annotation.gtf.gz
 

```bash
# Usage: $genPseudoGtf [output_dir] [outfile_name]
$genPseudoGtf \
--outdir $outputDir \
--gencode $outputDir/gencode.v49.annotation.gtf \
--pghum_file $outputDir/Homo_sapiens_internal_id.tsv 
``` 


