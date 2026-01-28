# PseudoPipe - installation and usage 

When you predict pseudogenes using PseudoPipe first time, we suggest you to run PseudoPipe step by step.

Here shows an example of using PseudoPipe to predict pseudogenes in humans.

To cite Pseudopipe, please refer to the following publication:
DOI 10.1093/bioinformatics/btl116  

> **Citation**  
> Zhang Z, Carriero N, Zheng D, Karro J, Harrison PM, Gerstein M. *PseudoPipe: an automated pseudogene identification pipeline*. Bioinformatics. 2006 Jun 15;22(12):1437-9.

This repo contains the version of PseudoPipe (2026) which does NOT install via Conda. To install via Conda go to ... # TODO 

For more information visit http://www.pseudogene.org/pseudopipe/ and https://www.gersteinlab.org/

---

## Step 0. Requirements

- Unix-like OS (tested on Ubuntu, bash shell)  
- Python ≥ 3.1 
- BLAST+ ≥ 2.16.0 (Download at [NCBI BLAST download page](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/))
- FASTA 35.1.5 (Download at [FASTA download page](https://fasta.bioch.virginia.edu/wrpearson/fasta/fasta33-35/))
- PseudoPipe 



## Step 1. Prepare Working Directories

 Create an input and output directories and a species directory in the input and output
```bash
mkdir ppipe_input
mkdir ppipe_output
mkdir ppipe_input/human
mkdir ppipe_output/human

```

---

## Step 2. Download ENSEMBL Data

```bash
cd pathTo/ppipe_input/human # enter path for your input species directory
pathTo/PseudoPipe/bin/downloadEnsemblData.sh ./
```
1. Follow prompts to select species name (exact match with ensembl species name is required e.g., homo_sapiens)
2. Select Ensembl release: the number of required release number or type "current" for the latest release 

Files will download into the respective species directory.

### Fallback: Manual download (for species not listed)

```bash
cd pathTo/ppipe_input/human
mkdir dna pep mysql
```

Download DNA files into the dna directory (do not decompress .gz):

* https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.*.fa.gz 

Download peptide file into the pep directory:


* https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz 


Download MySQL annotation files into the mysql directory: 


* https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_core_115_38/exon_transcript.txt.gz 
* https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_core_115_38/exon.txt.gz
* https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_core_115_38/homo_sapiens_core_115_38.sql.gz
* https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_core_115_38/seq_region.txt.gz
* https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_core_115_38/transcript.txt.gz
* https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_core_115_38/translation.txt.gz


## Step 3. Process ENSEMBL Files
Set the env.sh and put in the same dir as processEnsemblFiles.sh (Configure the environment paths if needed)

```bash
nano pathTo/PseudoPipe/bin/env.sh
```

```bash
#!/bin/sh

if [ ! -z "$PSEUDOPIPE_ENV" ]; then source $PSEUDOPIPE_ENV; return; fi

# Pseudopipe configuration
export PSEUDOPIPE_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")/../" && pwd)
export pseudopipe=${PSEUDOPIPE_HOME}/core/runScripts.py
export genPgeneResult=${PSEUDOPIPE_HOME}/ext/genPgeneResult.sh
export genFullAln=${PSEUDOPIPE_HOME}/ext/genFullAln.sh
export fastaSplitter=${PSEUDOPIPE_HOME}/ext/splitFasta.py
export sqDedicated=${PSEUDOPIPE_HOME}/ext/sqDedicated.py
export sqDummy=${PSEUDOPIPE_HOME}/ext/sqDummy.py
export blastHandler=${PSEUDOPIPE_HOME}/core/processBlastOutput.py
export extractExLoc=${PSEUDOPIPE_HOME}/core/extractKPExonLocations-April2025.py 

# Python configuration
export pythonExec=/usr/bin/python

# Alignment tools configuration
export PATH=${PSEUDOPIPE_HOME}/dependencies/ncbi-blast-2.16.0+/bin:$PATH
export makeblastdb=${PSEUDOPIPE_HOME}/dependencies/ncbi-blast-2.16.0+/bin/makeblastdb
export blastExec=${PSEUDOPIPE_HOME}/dependencies/ncbi-blast-2.16.0+/bin/tblastn
export fastaExec=${PSEUDOPIPE_HOME}/dependencies/fasta-35.1.5/tfasty35

```

Process files to format genome database for BLAST from your input directory:

```bash
cd pathTo/ppipe_input/human
pathTo/PseudoPipe/bin/processEnsemblFiles.sh ./
```

Check that masked DNA database files exist (dna_rm.fa, .nhr, .nin, .nsq, etc.).
If missing, create BLAST database manually:

```bash
makeblastdb -in dna_rm.fa -dbtype nucl -out dna_rm -parse_seqids -blastdb_version 5 
```


## Step 4. Create output directories and generate BLAST Jobs
Run the main pipeline script:

```bash
pathTo/PseudoPipe/ext/ppipe.sh \
pathTo/ppipe_output/human \
pathTo/ppipe_input/human/dna/dna_rm.fa \
pathTo/ppipe_input/human/dna/Homo_sapiens.GRCh38.dna.chromosome.%s.fa \
pathTo/ppipe_input/human/pep/Homo_sapiens.GRCh38.pep.all.fa \
pathTo/ppipe_input/human/mysql/chr%s_exLocs \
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

## Step 6. Submit and Run BLAST Jobs
Submit the jobs generated in blast/jobs (using your HPC scheduler).

Wait for completion; .out files will appear in blast/output/.


## Step 7. Process BLAST Output

```bash
cd "pathTo/ppipe_output/human/blast/processed"
```

Create job list to process BLAST results:

```bash
echo "cd $(pwd); pathTo/PseudoPipe/core/processBlastOutput.py \
    "pathTo/ppipe_input/human/pep/Homo_sapiens.GRCh38.pep.all.fa" \
    'split\d{4}.Out\Z' \
    ../output; touch processed.stamp" > jobs
```

Submit jobs using your scheduler.
There should be files in the processed directory. 



## Step 8. Run PseudoPipe on Minus Strand

Set setenvPipelineVars.sh

```bash
nano "pathTo/PseudoPipe/bin/setenvPipelineVars.sh"
```

```bash
#!/bin/bash

inputDir="pathTo/ppipe_input/human"
dataDir="pathTo//ppipe_output/human"

export PSEUDOPIPE_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")/../" && pwd)
export BlastoutSortedTemplate=${dataDir}/blast/processed/%s_P_blastHits.sorted
export ChromosomeFastaTemplate=${inputDir}/dna/Homo_sapiens.GRCh38.dna.chromosome.%s.fa # Change this
export ExonMaskTemplate=${inputDir}/mysql/chr%s_exLocs
export ExonMaskFields='2 3'
export FastaProgram=${PSEUDOPIPE_HOME}/dependencies/fasta-35.1.5/tfasty35
export ProteinQueryFile=${inputDir}/pep/Homo_sapiens.GRCh38.pep.all.fa
```

Create jobs: <br>
(Edit the commands for your own paths)

```bash
cd "pathTo/ppipe_output/human/pgenes/minus"
```

```bash
ms=$(cd ../../blast/processed ; for f in *_M_*sorted; do echo ${f/_M_blastHits.sorted/}; done)

for c in $ms; do echo " cd $(pwd); source  pathTo/PseudoPipe/bin/setenvPipelineVars.sh; touch stamp/$c.Start ;  pathTo/PseudoPipe/core/runScripts.py $c > log/$c.log 2>&1; touch stamp/$c.Stop "; done > jobs 
done > jobs
```

Submit jobs.

You should see the following directories on success. (Check log if errors occur) 
* pgenes
* pexons
* polya
* step_3
* gff 


## Step 9. Run PseudoPipe on Plus Strand

Set setenvPipelineVars.sh again for the plus strand, change the path to "BlastoutSortedTemplate" from "%s_M_blastHits.sorted" to "%s_P_blastHits.sorted"

```bash
nano "pathTo/PseudoPipe/bin/setenvPipelineVars.sh"
```

```bash
#!/bin/bash

inputDir="pathTo/ppipe_input/human"
dataDir="pathTo//ppipe_output/human"

export PSEUDOPIPE_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")/../" && pwd)
export BlastoutSortedTemplate=${dataDir}/blast/processed/%s_P_blastHits.sorted # Change this 
export ChromosomeFastaTemplate=${inputDir}/dna/Homo_sapiens.GRCh38.dna.chromosome.%s.fa
export ExonMaskTemplate=${inputDir}/mysql/chr%s_exLocs
export ExonMaskFields='2 3'
export FastaProgram=${PSEUDOPIPE_HOME}/dependencies/fasta-35.1.5/tfasty35
export ProteinQueryFile=${inputDir}/pep/Homo_sapiens.GRCh38.pep.all.fa
```

Create jobs: <br>
(Edit the commands for your own paths)
```bash
cd "pathTo/ppipe_output/human/pgenes/plus"
```

```bash
ms=$(cd ../../blast/processed; for f in *_P_*sorted; do echo ${f/_P_blastHits.sorted/}; done)

for c in $ms; do echo " cd $(pwd); source  pathTo/PseudoPipe/bin/setenvPipelineVars.sh; touch stamp/$c.Start ;  pathTo/PseudoPipe/core/runScripts.py $c > log/$c.log 2>&1; touch stamp/$c.Stop "; done > jobs 
```

You should see the following directories on success. (Check log if errors occur) 
* pgenes
* pexons
* polya
* step_3
* gff 

## Step 10. Generate Final Results
Generate pseudogene annotation file:

```bash
pathTo/PseudoPipe/ext/genPgeneResult.sh \
pathTo/ppipe_output/human \
Homo_sapiens_3.0.pgene.txt
```

Generate pseudogene annotation GTF file:

```bash
#TODO 

pathTo/PseudoPipe/ext/\
pathTo/ppipe_output/human \
Homo_sapiens_3.0.pgene.txt
```

Generate pseudogene alignment file:

```bash
pathTo/PseudoPipe/ext/genFullAln.sh \
pathTo/ppipe_output/human \
Homo_sapiens_3.0.pgene.align.gz
```

Generate exon annotation file:

```bash
pathTo/PseudoPipe/ext/genPgeneResultExon.sh \
pathTo/ppipe_output/human \
Homo_sapiens.Homo_sapiens_3.0.pexon.txt
```
---

