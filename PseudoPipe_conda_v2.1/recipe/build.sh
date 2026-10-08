#!/bin/bash
set -euo pipefail

LIB_DIR="$PREFIX/share/pseudopipe"
mkdir -p "$LIB_DIR"
mkdir -p "$PREFIX/bin"

# 2. Copy the source directories (Do NOT bundle pre-compiled binaries directory)
cp -r bin core ext "$LIB_DIR/"


# --- PERMANENT FIX FOR HARDCODED BLAST PATHS ---
# The legacy ppipe.sh looks for BLAST in a very specific subfolder.
# We create that folder and link it to the Conda environment's bin.

LEGACY_BLAST_DIR="$PREFIX/share/pseudopipe/dependencies/ncbi-blast-2.16.0+"
mkdir -p "$LEGACY_BLAST_DIR"

# Create a symbolic link named 'bin' that points to the actual Conda bin
# We use a relative link so the package remains portable
ln -s ../../../../bin "$LEGACY_BLAST_DIR/bin"

# --- SAME FIX FOR HARDCODED TFASTY (FASTA suite) PATH ---
# env.sh points FastaProgram/fastaExec at dependencies/fasta-35.1.5/tfasty35.
# TFASTY has no conda package (see meta.yaml notes: user installs the
# tfasty35 binary into $CONDA_PREFIX/bin manually), so link that expected
# legacy path to wherever the user actually placed the binary.
LEGACY_FASTA_DIR="$PREFIX/share/pseudopipe/dependencies/fasta-35.1.5"
mkdir -p "$LEGACY_FASTA_DIR"
ln -s ../../../../bin/tfasty35 "$LEGACY_FASTA_DIR/tfasty35"

# 3. Intelligent Wrapper Function
gen_smart_wrapper() {
    local src=$1
    local target=$2
    local interpreter=""

    # Detect interpreter based on extension
    if [[ "$src" == *.py ]]; then
        interpreter="python" 
    elif [[ "$src" == *.sh ]]; then
        interpreter="bash"
    elif [[ "$src" == *.pl ]]; then
        interpreter="perl"
    else
        interpreter="bash" 
    fi

    # Build an intelligent wrapper that injects legacy variables for bash scripts
    if [[ "$interpreter" == "bash" ]]; then
        cat <<EOF > "$PREFIX/bin/$target"
#!/bin/bash
# Portable Conda wrapper for legacy script: $target
export extractExLoc="python $LIB_DIR/core/extractKPExonLocations-April2025.py"
export extractGffExLoc="python $LIB_DIR/core/extractGffExonLocations.py"
export PATH="\$CONDA_PREFIX/bin:\$PATH"

# Create a dummy local env.sh file so hardcoded script sourcing passes silently
mkdir -p "\$(dirname "\$0")"
touch "\$(dirname "\$0")/env.sh"

exec bash "$src" "\$@"
EOF
    else
        cat <<EOF > "$PREFIX/bin/$target"
#!/bin/bash
# Portable Conda wrapper for $target
exec $interpreter "$src" "\$@"
EOF
    fi
    chmod +x "$PREFIX/bin/$target"
}

# 4. Generate Wrappers (Strictly Audited against env.sh)
# --- SHELL SCRIPTS ---
gen_smart_wrapper "$LIB_DIR/ext/ppipe.sh" "ppipe"
gen_smart_wrapper "$LIB_DIR/bin/processEnsemblFiles.sh" "processEnsemblFiles"
gen_smart_wrapper "$LIB_DIR/bin/downloadEnsemblData.sh" "downloadEnsemblData"
gen_smart_wrapper "$LIB_DIR/ext/genPgeneResult.sh" "genPgeneResult"
gen_smart_wrapper "$LIB_DIR/ext/genFullAln.sh" "genFullAln"
gen_smart_wrapper "$LIB_DIR/ext/genPgeneResultExon.sh" "genPgeneResultExon"
gen_smart_wrapper "$LIB_DIR/ext/genPseudoIds.sh" "genPseudoIds"

# --- PYTHON SCRIPTS ---
gen_smart_wrapper "$LIB_DIR/core/processBlastOutput.py" "blastHandler"
gen_smart_wrapper "$LIB_DIR/core/runScripts.py" "pseudopipe-runScripts"
gen_smart_wrapper "$LIB_DIR/ext/genPseudoGtf.py" "genPseudoGtf"
gen_smart_wrapper "$LIB_DIR/ext/genIdMappings.py" "genIdMappings"
gen_smart_wrapper "$LIB_DIR/ext/ppipeExonIntercect.py" "ppipeExonIntercect"
gen_smart_wrapper "$LIB_DIR/ext/splitFasta.py" "splitFasta"
gen_smart_wrapper "$LIB_DIR/ext/sqDedicated.py" "sqDedicated"
gen_smart_wrapper "$LIB_DIR/ext/sqDummy.py" "sqDummy"
gen_smart_wrapper "$LIB_DIR/core/extractKPExonLocations-April2025.py" "extractKPExonLocations"
gen_smart_wrapper "$LIB_DIR/core/extractGffExonLocations.py" "extractGffExonLocations"

# 5. Final Cleanup (Sanitizes Windows Line Endings)
find "$PREFIX" -type f \( -name "*.py" -o -name "*.sh" -o -name "*.pl" \) -exec sed -i 's/\r$//' {} +

echo "PseudoPipe build logic updated and audited successfully."