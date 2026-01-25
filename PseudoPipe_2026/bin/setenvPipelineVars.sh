#!/bin/bash

dataDir=/gpfs/gibbs/pi/gerstein/yz2478/newpynewblast//ppipe_output/human

export BlastoutSortedTemplate=${dataDir}/blast/processed/%s_P_blastHits.sorted
export ChromosomeFastaTemplate=/gpfs/gibbs/pi/gerstein/yz2478/newpynewblast/ppipe_input/human/dna/Homo_sapiens.GRCh38.dna.chromosome.%s.fa
export ExonMaskTemplate=/gpfs/gibbs/pi/gerstein/yz2478/newpynewblast/ppipe_input/human/mysql/chr%s_exLocs
export ExonMaskFields='2 3'
export FastaProgram=/gpfs/gibbs/pi/gerstein/yz2478/newpynewblast/PseudoPipe/dependencies/fasta-35.1.5/tfasty35
export ProteinQueryFile=/gpfs/gibbs/pi/gerstein/yz2478/newpynewblast/ppipe_input/human/pep/Homo_sapiens.GRCh38.pep.all.fa
