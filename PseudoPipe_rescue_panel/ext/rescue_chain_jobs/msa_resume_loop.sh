#!/bin/bash
# msa_resume_loop.sh <peptides.fa> <msa_dir> [max_rounds=6] -- fetch one MSA per fasta record from the remote ColabFold
# MMseqs2 server, in rounds that resume from the a3m files already on disk.
#
# Each round counts the a3m present, writes the records that still lack one to <msa_dir>/_outstanding.fa and runs
#   colabfold.batch --msa-only --msa-mode mmseqs2_uniref_env _outstanding.fa <msa_dir>
# (ColabFold resumes on the jobname alone; the record ids carry the peptide's sha1, so a resumed a3m always belongs to its
# peptide). A failed round (server down, client killed) is reported and retried after 30 s. The ColabFold python is
# COLABFOLD_PY, or COLABFOLD_ROOT/colabfold-conda/bin/python3.10 (both set in config/cluster.env); the script stops at once
# when neither is set.
# Inputs : the peptide fasta (ids = jobnames) and the a3m files already in <msa_dir>
# Outputs: <msa_dir>/<id>.a3m for every record, <msa_dir>/_outstanding.fa (the last round's request); on stdout one
#          '[date] round i/N : have/want a3m present' line per round and a final 'FINAL: have/want a3m in <dir>' line
# Exit   : 0 when every record has its a3m ('[msa] complete'); 1 when some are still missing after max_rounds ('[msa] INCOMPLETE')
#          or when no ColabFold python is configured
set -eo pipefail

FA=${1:?peptides fasta}
MSADIR=${2:?msa output dir}
ROUNDS=${3:-6}
CFPY=${COLABFOLD_PY:-${COLABFOLD_ROOT:+$COLABFOLD_ROOT/colabfold-conda/bin/python3.10}}
: "${CFPY:?COLABFOLD_PY or COLABFOLD_ROOT unset -- set it in config/cluster.env}"
export MPLBACKEND=agg
export TF_FORCE_UNIFIED_MEMORY=1
export XLA_PYTHON_CLIENT_MEM_FRACTION=4.0
mkdir -p "$MSADIR"

# `ls glob | wc -l` under pipefail fails on an empty glob and set -e would then stop the script silently; find does not
n_a3m () { find "$1" -maxdepth 1 -name '*.a3m' | wc -l; }

want=$(grep -c '^>' "$FA")
for i in $(seq 1 "$ROUNDS"); do
  have=$(n_a3m "$MSADIR")
  echo "[$(date +%F\ %T)] round $i/$ROUNDS : $have/$want a3m present"
  if [ "$have" -ge "$want" ]; then echo "[msa] complete"; break; fi

  # outstanding = fasta records with no a3m of that jobname yet
  OUT_FA="$MSADIR/_outstanding.fa"
  python3 - "$FA" "$MSADIR" "$OUT_FA" <<'PY'
import os, sys
fa, msadir, out = sys.argv[1:4]
seqs, k = {}, None
for ln in open(fa):
    ln = ln.rstrip("\n")
    if ln.startswith(">"):
        k = ln[1:].split()[0]; seqs[k] = ""
    elif k:
        seqs[k] += ln.strip()
todo = {k: v for k, v in seqs.items()
        if not os.path.exists(os.path.join(msadir, k + ".a3m"))}
with open(out, "w") as fh:
    for k, v in todo.items():
        fh.write(f">{k}\n{v}\n")
print(f"[msa] outstanding: {len(todo)}/{len(seqs)}")
PY

  echo "[$(date +%H:%M:%S)] MSA-only via remote MMseqs2 ($OUT_FA -> $MSADIR)"
  if "$CFPY" -m colabfold.batch --msa-only --msa-mode mmseqs2_uniref_env "$OUT_FA" "$MSADIR"; then
    echo "[$(date +%H:%M:%S)] MSAs: $(ls "$MSADIR"/*.a3m 2>/dev/null | wc -l) a3m files"
  else
    echo "[msa] round $i failed (server?) — retrying"
  fi
  sleep 30
done

have=$(n_a3m "$MSADIR")
echo "[$(date +%F\ %T)] FINAL: $have/$want a3m in $MSADIR"
[ "$have" -eq "$want" ] || { echo "[msa] INCOMPLETE"; exit 1; }
