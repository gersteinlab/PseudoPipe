#!/bin/bash
set -euo pipefail

# FASTA 35 ships a flat source tree: the .c files and the per-platform
# Makefiles sit together at the top level, and Makefile.linux pulls in the
# program rules via Makefile35m.common -> Makefile.pcom.
case "$(uname -s)" in
    Darwin) MK=Makefile.os_x86 ;;
    *)      MK=Makefile.linux  ;;
esac

# FASTA 35 is 2007-era C and relies on implicit function declarations
# (getopt, among others). Compilers from GCC 14 on make that an error by
# default, so downgrade it rather than patching upstream sources.
# -std=gnu17: FASTA 35 uses K&R-style declarations, where an empty parameter
# list means "unspecified arguments". C23 redefines that to mean (void), which
# turns every such call into an error. Pinning the standard is cleaner than
# rewriting 2007 sources, and keeps the compiled behaviour identical.
PERMISSIVE="-std=gnu17 -Wno-implicit-function-declaration -Wno-implicit-int -Wno-return-mismatch"
make -f "$MK" tfasty35 CC="${CC:-gcc} -g -O $PERMISSIVE"

mkdir -p "$PREFIX/bin"
install -m 0755 tfasty35 "$PREFIX/bin/tfasty35"
