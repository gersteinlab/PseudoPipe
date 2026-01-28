#!/bin/bash

inputDir=/gpfs/gibbs/pi/gerstein/yz2478/newpynewblast/ppipe_input/human
dataDir=/gpfs/gibbs/pi/gerstein/yz2478/newpynewblast/ppipe_output/human

export PSEUDOPIPE_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")/../" && pwd)
export BlastoutSortedTemplate=${dataDir}/blast/processed/%s_P_blastHits.sorted # Change this
export ChromosomeFastaTemplate=${inputDir}/dna/Homo_sapiens.GRCh38.dna.chromosome.%s.fa
export ExonMaskTemplate=${inputDir}/mysql/chr%s_exLocs
export ExonMaskFields='2 3'
export FastaProgram=${PSEUDOPIPE_HOME}/dependencies/fasta-35.1.5/tfasty35
export ProteinQueryFile=${inputDir}/pep/Homo_sapiens.GRCh38.pep.all.fa
