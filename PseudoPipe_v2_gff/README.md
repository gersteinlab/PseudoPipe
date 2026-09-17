# PseudoPipe (GFF/GTF input version) - installation and usage 

## Introduction 
When you predict pseudogenes using PseudoPipe first time, we suggest you to run PseudoPipe step by step. Here shows an example of using PseudoPipe to predict pseudogenes in humans. 

This version of PseudoPipe builds its exon masks from a single genome annotation in GTF or GFF3 format (plain or gzipped) instead of the six Ensembl MySQL dump tables required by PseudoPipe_v2. Everything else is identical to PseudoPipe_v2; with an Ensembl GTF it reproduces PseudoPipe_v2's pseudogene calls exactly. Non-Ensembl annotations are also accepted, as long as the chromosome names match the DNA FASTA files. For CAT/Liftoff-style annotations (e.g. CHM13/T2T), pass `--gene-level` to `extractGffExonLocations.py` to mask every isoform of a matched gene.

It is suggested that you run PseudoPipe using an HPC scheduler (like Slurm or PBS). 


## References 
To cite Pseudopipe, please refer to the following publication:
[DOI 10.1093/bioinformatics/btl116](https://doi.org/10.1093/bioinformatics/btl116)

> **Citation**  
> Zhang Z, Carriero N, Zheng D, Karro J, Harrison PM, Gerstein M. *PseudoPipe: an automated pseudogene identification pipeline*. Bioinformatics. 2006 Jun 15;22(12):1437-9.

For more information visit http://www.pseudogene.org/pseudopipe/ and https://www.gersteinlab.org/

## Instructions

### Step 0. Requirements

- Unix-like OS (tested on Ubuntu, bash shell)  
- Python ≥ 3.1 
- BLAST+ ≥ 2.16.0 (Download at [NCBI BLAST download page](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/))
- FASTA 35.1.5 (Download at [FASTA download page](https://fasta.bioch.virginia.edu/wrpearson/fasta/fasta33-35/))
- PseudoPipe 
```bash
git clone https://github.com/gersteinlab/PseudoPipe

cd PseudoPipe
```

```bash
cd PseudoPipe_v2
```



### Step 1. Prepare Working Directories

 Create an input and output directories and a species directory in the input and output
```bash
mkdir -p ppipe_input/human ppipe_output/human
```

Source the PseudoPipe environment.

```bash 
# Usage: source pseudoEnv.sh [input_dir] [output_dir]
source pathTo/PseudoPipe/bin/env.sh pathTo/ppipe_input/human pathTo/ppipe_output/human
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

Files will download into the respective species directory.

>#### Fallback: Manual download (for species not listed)
>
>```bash
>cd $inputDir
>mkdir dna pep gff
>```
>
>Download DNA files into the dna directory (do not decompress .gz):
>
>* https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.>chromosome.*.fa.gz 
>
>Download peptide file into the pep directory:
>
>* https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz 
>
>Download the GTF (or GFF3) annotation file into the gff directory (do not decompress .gz):
>
>* https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.gtf.gz
>
>(GFF3 works too, e.g. https://ftp.ensembl.org/pub/release-115/gff3/homo_sapiens/Homo_sapiens.GRCh38.115.gff3.gz)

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
# Usage: source pseudoEnv.sh [input_dir] [output_dir]
source pathTo/PseudoPipe/bin/env.sh pathTo/ppipe_input/human pathTo/ppipe_output/human
```

### Step 4. Process ENSEMBL Files


Process files to format genome database for BLAST from your input directory:

```bash
$processEnsemblFiles $inputDir
```

Check that masked DNA database files exist in the dna directory (dna_rm.fa, .nhr, .nin, .nsq, etc.).
If missing, create BLAST database manually:

```bash
makeblastdb -in dna_rm.fa -dbtype nucl -out dna_rm -parse_seqids -blastdb_version 5 
```


### Step 5. Create output directories and generate BLAST Jobs
Run the main pipeline script:

```bash
$ppipe \
   "$outputDir" \
   "$inputDir/dna/dna_rm.fa" \
   "$inputDir/dna/*.dna.chromosome.%s.fa" \
   "$inputDir/pep/*.pep.all.fa" \
   "$inputDir/gff/chr%s_exLocs" \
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


ms=$(cd ../../blast/processed && for f in *_M_blastHits.sorted; do echo ${f/_M_blastHits.sorted/}; done)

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

Read more about output files at: https://github.com/gersteinlab/PseudoPipe/blob/main/PseudoPipe_v2/GTF.md 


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


