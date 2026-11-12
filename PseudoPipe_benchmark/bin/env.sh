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
export extractExLoc=$PSEUDOPIPE_HOME/core/extractKPExonLocations-Aug2016.py # extractKPExonLocations-Jan2016.py

# Python configuration
export pythonExec=python2


# Alignment tools configuration
# Resolve to a dependencies/ tree if one has been installed beside this
# directory, otherwise to PATH. Falling back to the bare command name makes a
# missing tool fail with a readable "command not found" rather than silently
# running nothing. See the README for where to get BLAST 2.2.13 and FASTA 35.1.5.
_pp_resolve() {   # _pp_resolve <bundled path> <command name>
    if [ -x "$1" ]; then printf '%s\n' "$1"
    elif command -v "$2" >/dev/null 2>&1; then command -v "$2"
    else printf '%s\n' "$2"
    fi
}
export formatDB=$(_pp_resolve "$PSEUDOPIPE_HOME/dependencies/blast-2.2.13/bin/formatdb" formatdb)
export blastExec=$(_pp_resolve "$PSEUDOPIPE_HOME/dependencies/blast-2.2.13/bin/blastall" blastall)
export fastaExec=$(_pp_resolve "$PSEUDOPIPE_HOME/dependencies/fasta-35.1.5/tfasty35" tfasty35)



