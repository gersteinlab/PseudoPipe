#!/bin/bash
set -euo pipefail

# FASTA 35 ships a flat source tree: the .c files and the per-platform
# Makefiles sit together at the top level, and Makefile.linux pulls in the
# program rules via Makefile35m.common -> Makefile.pcom.
case "$(uname -s)" in
    Darwin) MK=Makefile.os_x86 ;;
    *)      MK=Makefile.linux  ;;
esac

make -f "$MK" tfasty35 CC="${CC:-gcc} -g -O"

mkdir -p "$PREFIX/bin"
install -m 0755 tfasty35 "$PREFIX/bin/tfasty35"
