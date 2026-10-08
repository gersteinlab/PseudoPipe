# Pseudogene prediction using PseudoPipe

This is the protocol for legacy PseudoPipe, also kept in its original
rendered form as [README/ppipe_protocol.html](README/ppipe_protocol.html)
and [README/ppipe_protocol.Rmd](README/ppipe_protocol.Rmd).

When you predict pseudogenes using PseudoPipe first time, we suggest you to run PseudoPipe step by step. 

Here shows an example of using PseudoPipe to predict pseudogenes in chimpanzee.

To cite Pseudopipe, please refer to the following publication:

**Zhang Z, Carriero N, Zheng D, Karro J, Harrison PM, Gerstein M. PseudoPipe: an automated pseudogene identification pipeline. Bioinformatics. 2006 Jun 15;22(12):1437-9.**


### Step 0. Requirements
- Unix (all software was run on bash in Ubuntu)
- Python 2.0
- blast-2.2.13
- fasta-35.1.5
- PseudoPipe

### Step 1. Create an input and output directories
```
mkdir ppipe_input
mkdir ppipe_output
```

### Step 2. Create a species directory in the input and output
```
mkdir ppipe_input/panTro3
mkdir ppipe_output/panTro3
```

### Step 3. Download files in the ppipe_input directory (DO NOT do gunzip)
#### Step 3.1
Download DNA files from ENSEMBL.
```
mkdir dna
```
Then download the following files in this directory:

- ftp://ftp.ensembl.org/pub/release-99/fasta/pan_troglodytes/dna/Pan_troglodytes.Pan_tro_3.0.dna.chromosome.*.fa.gz
- ftp://ftp.ensembl.org/pub/release-99/fasta/pan_troglodytes/dna/Pan_troglodytes.Pan_tro_3.0.dna_rm.chromosome.*.fa.gz

#### Step 3.2
Download peptide file from ENSEMBL.
```
mkdir pep
```
Then download the following file in this directory:

- ftp://ftp.ensembl.org/pub/release-99/fasta/pan_troglodytes/pep/Pan_troglodytes.Pan_tro_3.0.pep.all.fa.gz


#### Step 3.3
Download mySQL files from ENSEMBL.
```
mkdir mysql
```
Then download the following files in this directory:

- ftp://ftp.ensembl.org/pub/release-99/mysql/pan_troglodytes_core_99_3/exon_transcript.txt.gz
- ftp://ftp.ensembl.org/pub/release-99/mysql/pan_troglodytes_core_99_3/exon.txt.gz
- ftp://ftp.ensembl.org/pub/release-99/mysql/pan_troglodytes_core_99_3/pan_troglodytes_core_99_3.sql.gz
- ftp://ftp.ensembl.org/pub/release-99/mysql/pan_troglodytes_core_99_3/seq_region.txt.gz
- ftp://ftp.ensembl.org/pub/release-99/mysql/pan_troglodytes_core_99_3/transcript.txt.gz
- ftp://ftp.ensembl.org/pub/release-99/mysql/pan_troglodytes_core_99_3/translation.txt.gz


### Step 4. Process the downloaded files
#### Step 4.1
Set the env.sh and put in the same dir as processEnsemblFiles.sh
```
#!/bin/sh

if [ ! -z "$PSEUDOPIPE_ENV" ]; then source $PSEUDOPIPE_ENV; return; fi

# Pseudopipe configuration
export PSEUDOPIPE_HOME=`cd \`dirname $0\`/../; pwd`
export pseudopipe=$PSEUDOPIPE_HOME/core/runScripts.py
export genPgeneResult=$PSEUDOPIPE_HOME/ext/genPgeneResult.sh
export genFullAln=$PSEUDOPIPE_HOME/ext/genFullAln.sh
export fastaSplitter=$PSEUDOPIPE_HOME/ext/splitFasta.py
export sqDedicated=$PSEUDOPIPE_HOME/ext/sqDedicated.py
export sqDummy=$PSEUDOPIPE_HOME/ext/sqDummy.py
export blastHandler=$PSEUDOPIPE_HOME/core/processBlastOutput.py
export extractExLoc=$PSEUDOPIPE_HOME/core/extractKPExonLocations-Aug2016.py

# Python configuration
export pythonExec=/bin/python2

# Alignment tools configuration
export formatDB=pathTo/blast-2.2.13/bin/formatdb
export blastExec=pathTo/blast-2.2.13/bin/blastall
export fastaExec=pathTo/fasta-35.1.5/tfasty35
```

#### Step 4.2
```
cd ppipe_input/panTro3/
pathTo/PseudoPipe/bin/processEnsemblFiles.sh ./
```

#### Step 4.3
Check if the formatting of the database worked. You should have the following files in the dna:

- dna_rm.fa
- dna_rm.fa.nhr
- dna_rm.fa.nin
- dna_rm.fa.nsd
- dna_rm.fa.nsi
- dna_rm.fa.nsq

If you cannot see them, try the following command:
```
formatdb -i dna_rm.fa -o T -p F
```

### Step 5. Create the output directories and blast jobs
```
pathTo/PseudoPipe/ext/ppipe.sh \
pathTo/ppipe_output/panTro3 \
pathTo/ppipe_input/panTro3/dna/dna_rm.fa \
pathTo/ppipe_input/panTro3/dna/Pan_troglodytes.Pan_tro_3.0.dna.chromosome.%s.fa \
pathTo/ppipe_input/panTro3/pep/Pan_troglodytes.Pan_tro_3.0.pep.all.fa \
pathTo/ppipe_input/panTro3/mysql/chr%s_exLocs \
0
```

You should have the following directories in the ppipe_output/panTro3:

- blast
- dna
- pep
- pgenes

In the blast directory, you should have the following files:

- splitted pep files naming split*
- jobs
- output (dir)
- processed (dir)
- stamps (dir)
- status (dir)


### Step 6. Submit and do the blast jobs
This step will take a long time.

### Step 7. Process the blast output
#### Step 7.1
Create job list.
```
cd pathTo/ppipe_output/panTro3/blast/processed/

echo " cd $(pwd); pathTo/PseudoPipe/core/processBlastOutput.py pathTo/ppipe_input/panTro3/pep/Pan_troglodytes.Pan_tro_3.0.pep.all.fa  'split\d{4}.Out\Z' pathTo/output   ; touch processed.stamp " > jobs
```

#### Step 7.2
Submit the jobs.


### Step 8. Results on the minus strand
#### Step 8.1
Set setenvPipelineVars.sh
```
dataDir=pathTo/ppipe_output/panTro3

export BlastoutSortedTemplate=${dataDir}/blast/processed/%s_M_blastHits.sorted
export ChromosomeFastaTemplate=pathTo/ppipe_input/panTro3/dna/Pan_troglodytes.Pan_tro_3.0.dna.chromosome.%s.fa 
export ExonMaskTemplate=pathTo/ppipe_input/panTro3/mysql/chr%s_exLocs
export ExonMaskFields='2 3'
export FastaProgram=pathTo/fasta-35.1.5/tfasty35
export ProteinQueryFile=pathTo/ppipe_input/panTro3/pep/Pan_troglodytes.Pan_tro_3.0.pep.all.fa
```

#### Step 8.2
Create job list.
```
cd pathTo/ppipe_output/panTro3/pgenes/minus

ms=$(cd ../../blast/processed ; for f in *_M_*sorted; do echo ${f/_M_blastHits.sorted/}; done)

for c in $ms; do echo " cd $(pwd); source ./setenvPipelineVars; touch stamp/$c.Start ;  pathTo/PseudoPipe/core/runScripts.py $c > log/$c.log 2>&1; touch stamp/$c.Stop "; done > jobs
```

#### Step 8.3
Submit the jobs.


### Step 9. Results on the plus strand
#### Step 9.1
Set setenvPipelineVars.sh
```
dataDir=pathTo/ppipe_output/panTro3

export BlastoutSortedTemplate=${dataDir}/blast/processed/%s_P_blastHits.sorted
export ChromosomeFastaTemplate=pathTo/ppipe_input/panTro3/dna/Pan_troglodytes.Pan_tro_3.0.dna.chromosome.%s.fa 
export ExonMaskTemplate=pathTo/ppipe_input/panTro3/mysql/chr%s_exLocs
export ExonMaskFields='2 3'
export FastaProgram=pathTo/fasta-35.1.5/tfasty35
export ProteinQueryFile=pathTo/ppipe_input/panTro3/pep/Pan_troglodytes.Pan_tro_3.0.pep.all.fa
```

#### Step 9.2
Create job list
```
cd ppipe_output/panTro3/pgenes/plus

ms=$(cd ../../blast/processed ; for f in *_P_*sorted; do echo ${f/_P_blastHits.sorted/}; done)

for c in $ms; do echo " cd $(pwd); source ./setenvPipelineVars; touch stamp/$c.Start ;  pathTo/PseudoPipe/core/runScripts.py $c > log/$c.log 2>&1; touch stamp/$c.Stop "; done > jobs
```

#### Step 9.3
Submit the jobs.


### Step 10. Generate final results files
#### Step 10.1
Generate pseudogene annotations.
```
pathTo/PseudoPipe/ext/genPgeneResult.sh \
pathTo/ppipe_output/panTro3 \
Pan_troglodytes.Pan_tro_3.0.pgene.txt
```

#### Step 10.2
Generate pseudogene alignment file.
```
pathTo/PseudoPipe/ext/genFullAln.sh \
pathTo/ppipe_output/panTro3 \
Pan_troglodytes.Pan_tro_3.0.pgene.align.gz
```

#### Step 10.3
Generate pseudogene exon annotations.
```
pathTo/PseudoPipe/ext/genPgeneResultExon.sh \
pathTo/ppipe_output/panTro3 \
Pan_troglodytes.Pan_tro_3.0.pexon.txt
```

