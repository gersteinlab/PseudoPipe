#!/bin/sh

if [ ! -z "$PSEUDOPIPE_ENV" ]; then source $PSEUDOPIPE_ENV; return; fi

# Pseudopipe configuration
export PSEUDOPIPE_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")/../" && pwd)
export pseudopipe=$PSEUDOPIPE_HOME/core/runScripts.py
export genPgeneResult=$PSEUDOPIPE_HOME/ext/genPgeneResult.sh
export genFullAln=$PSEUDOPIPE_HOME/ext/genFullAln.sh
export fastaSplitter=$PSEUDOPIPE_HOME/ext/splitFasta.py
export sqDedicated=$PSEUDOPIPE_HOME/ext/sqDedicated.py
export sqDummy=$PSEUDOPIPE_HOME/ext/sqDummy.py
export blastHandler=$PSEUDOPIPE_HOME/core/processBlastOutput.py
export extractExLoc=$PSEUDOPIPE_HOME/core/extractKPExonLocations-April2025.py # extractKPExonLocations-Jan2016.py

# Python configuration
export pythonExec=/usr/bin/python

# Alignment tools configuration
#export PATH=/gpfs/gibbs/pi/gerstein/yz2478/human_test/PseudoPipe/dependencies/ncbi-blast-2.16.0+/bin:$PATH
export PATH=$PSEUDOPIPE_HOME/dependencies/ncbi-blast-2.16.0+/bin:$PATH
export makeblastdb=$PSEUDOPIPE_HOME/dependencies/ncbi-blast-2.16.0+/bin/makeblastdb
export blastExec=$PSEUDOPIPE_HOME/dependencies/ncbi-blast-2.16.0+/bin/tblastn
export fastaExec=$PSEUDOPIPE_HOME/dependencies/fasta-35.1.5/tfasty35
