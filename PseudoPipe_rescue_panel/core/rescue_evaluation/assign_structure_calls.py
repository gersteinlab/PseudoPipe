#!/usr/bin/env python3
"""assign_structure_calls.py -- ColabFold model + Foldseek fold-recognition hits -> the CALL per locus.

    assign_structure_calls.py --peptides <peptide_metrics.tsv> --fold-dir <dir> --foldrec <tsv> --out <tsv>
                       [--query-manifest <txt>]

Caller: assign_structure_calls.sbatch, which tees stdout into structure/logs/call.log and reads CALL with `cut -f38`; the inputs are
structure/pep/peptide_metrics.tsv, structure/fold/ (the models) and structure/foldrec/foldrec_hits.tsv; the output is
structure/calls.tsv.

The CALL RULE is NOT implemented here. It is imported from foldrec.py, the frozen CALL rule (P0) -- SIG=1e-3, pLDDT>70
from CA B-factors, 3Di-TM = Foldseek's alntmscore, best hit = min E-value pooled over all three DBs with a STABLE sort
(ties break in CATH50 -> PDB -> SwissProt file order). No threshold is tuned, relaxed or re-derived. foldrec.py is
loaded from $RESCUE_FOLDREC_PY when that path exists, else from foldrec.py beside this file.

States (every locus in --peptides appears in --out, nothing is dropped):
    PENDING_GENEWISE(<gw_status>)     no peptide: GeneWise aborted or found nothing
    PENDING_FOLD(gate:<fold_status>)  a peptide exists, the fold gate excluded it
    PENDING_FOLD(no_model)            passed the gate, but no rank_001 model on disk
    PENDING_ALIGN(not_searched)       a model exists but its key is absent from the Foldseek query manifest
    PENDING_ALIGN(unverified_search)  no manifest could be established and the key has no hit rows
    DISORDERED / FOLDABLE_NO_HIT / STRUCT_HIT / STRUCT_RESCUE    the CALL rule (foldrec.call)

A missing Foldseek table is a hard error: with no table every folded locus would score FOLDABLE_NO_HIT, which asserts a
search that did not happen.

Also reported per locus: model length next to peptide length and stop count (ColabFold drops 'X' stop placeholders, so
`model_len_ok` asserts model_len == pep_len - n_stop_X), and byte-identical peptides grouped by pep_sha1 (`dup_group`,
`dup_group_size`) so a headline can be given per distinct structural object.
"""
import argparse
import glob
import importlib.util
import os
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from utils.tsv import read_tsv_any, write_tsv_crlf  # noqa: E402

# CALL strings that assert a real, completed structural search
SEARCHED_CALLS = ("STRUCT_RESCUE", "STRUCT_HIT", "FOLDABLE_NO_HIT", "DISORDERED")

# The 38 output columns, in order. CALL is column 38: assign_structure_calls.sbatch does `cut -f38`.
COLS = [
    "label", "cand_id", "parent_ensp", "chrom", "start", "end", "strand",
    "jobname", "pep_len", "n_stop_X", "pep_sha1", "dup_group", "dup_group_size",
    "gw_status", "gw_bits", "in_locus_frac", "locus_covered_frac", "coverage_correct", "ident_F_correct",
    "fold_status", "model", "model_len", "model_len_expected", "model_len_ok", "searched",
    "conf_pct", "conf_pct_exact", "longest_conf_run", "mean_plddt",
    "foldrec_E", "foldrec_3DiTM", "foldrec_fident", "foldrec_bits", "foldrec_alnlen", "foldrec_tlen",
    "foldrec_target", "foldrec_db", "CALL",
]


def load_foldrec():
    """foldrec.py as a module -- the CALL, imported, never re-written.

    $RESCUE_FOLDREC_PY when that path exists, else foldrec.py beside this file."""
    env = os.environ.get("RESCUE_FOLDREC_PY")
    beside = os.path.join(HERE, "foldrec.py")
    path = env if env and os.path.exists(env) else beside
    if not os.path.exists(path):
        sys.exit(f"[call] FATAL: foldrec.py not found: RESCUE_FOLDREC_PY={env!r}, beside this file: {beside}")
    spec = importlib.util.spec_from_file_location("assign_structure_calls_foldrec", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def rank001(fold_dir, key):
    """The rank_001 model of a jobname (the first match of the ColabFold file pattern, sorted)."""
    hits = sorted(glob.glob(f"{fold_dir}/{key}_unrelaxed_rank_001_*.pdb"))
    return hits[0] if hits else None


def load_query_manifest(foldrec_path, explicit):
    """Which keys did the Foldseek search actually cover?

    Order: explicit path -> <foldrec_dir>/query_manifest.txt (written by the foldrec job) -> the query dir the
    search built. Returns (None, None) if it cannot be established, which the caller must treat as "cannot
    verify", not as "everything was searched"."""
    if explicit:
        with open(explicit) as fh:
            return {ln.strip() for ln in fh if ln.strip()}, explicit
    d = os.path.dirname(os.path.abspath(foldrec_path))
    man = os.path.join(d, "query_manifest.txt")
    if os.path.exists(man):
        with open(man) as fh:
            return {ln.strip() for ln in fh if ln.strip()}, man
    qd = os.path.join(d, "query")
    if os.path.isdir(qd):
        keys = {os.path.basename(p)[:-4] for p in glob.glob(f"{qd}/*.pdb")}
        if keys:
            return keys, qd
    return None, None


def _dash(v):
    """'-' for a blank; 0 is a value, not a blank."""
    return "-" if v == "" else str(v)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--peptides", required=True, help="peptide_metrics.tsv (one row per locus)")
    ap.add_argument("--fold-dir", required=True, help="ColabFold output dir holding <jobname>_unrelaxed_rank_001_*.pdb")
    ap.add_argument("--foldrec", required=True, help="the Foldseek hit table (structure/foldrec/foldrec_hits.tsv)")
    ap.add_argument("--out", required=True, help="structure/calls.tsv (CRLF, 38 columns, CALL last)")
    ap.add_argument("--query-manifest", default=None,
                    help="keys the Foldseek search covered; else inferred beside --foldrec")
    a = ap.parse_args(argv)

    FR = load_foldrec()
    met = read_tsv_any(a.peptides)

    # ---- the Foldseek table is load-bearing; never fail open ---------------------------
    if not os.path.exists(a.foldrec):
        sys.exit(f"[call] FATAL: Foldseek table not found: {a.foldrec}\n"
                 f"        Refusing to continue: with no table every folded locus would "
                 f"score FOLDABLE_NO_HIT, which asserts a search that did not happen.")
    cf = FR.foldrec_best(a.foldrec)
    searched, searched_src = load_query_manifest(a.foldrec, a.query_manifest)
    if searched is None:
        print("[call] WARNING: no query manifest beside the Foldseek table and no query/ "
              "dir; falling back to 'a key with hits was searched'. A model with zero hit "
              "rows cannot then be told apart from one never searched.")
    print("[call] foldrec table: present"
          + (f"; query manifest: {len(searched)} keys from {searched_src}" if searched else ""))

    # ---- group byte-identical peptides -------------------------------------------------
    sha_count = Counter(m["pep_sha1"] for m in met if m.get("pep_sha1"))

    rows, n_notsearched = [], 0
    for m in met:
        key = m.get("jobname", "")
        pdb = rank001(a.fold_dir, key) if key else None
        fold = FR.foldability(pdb) if pdb else None
        c = cf.get(key)

        # ---- what actually happened, as a distinct state --------------------------------
        if not m.get("pep_len") or m["fold_status"] == "no_peptide":
            call = f"PENDING_GENEWISE({m['gw_status']})"
        elif m["fold_status"] != "fold":
            call = f"PENDING_FOLD(gate:{m['fold_status']})"
        elif fold is None:
            call = "PENDING_FOLD(no_model)"
        elif searched is not None and key not in searched:
            call = "PENDING_ALIGN(not_searched)"
            n_notsearched += 1
        elif searched is None and c is None:
            # cannot distinguish "searched, no rows" from "never searched"
            call = "PENDING_ALIGN(unverified_search)"
        else:
            call = FR.call(fold, c)          # the CALL rule, untouched

        # ---- model length vs peptide length ----------------------------------------------
        nX = int(m.get("n_stop_X") or 0)
        plen = int(m["pep_len"]) if m.get("pep_len") else 0
        exp = plen - nX if plen else ""
        mlen = fold["len"] if fold else ""
        rows.append(dict(
            label=m["label"], cand_id=m["cand_id"], parent_ensp=m["parent_ensp"],
            chrom=m["chrom"], start=m["start"], end=m["end"], strand=m["strand"],
            jobname=key, pep_len=m["pep_len"], n_stop_X=nX, pep_sha1=m["pep_sha1"],
            dup_group=m["pep_sha1"], dup_group_size=sha_count.get(m["pep_sha1"], 0),
            gw_status=m["gw_status"], gw_bits=m["gw_bits"],
            in_locus_frac=m["in_locus_frac"], locus_covered_frac=m["locus_covered_frac"],
            coverage_correct=m["coverage_correct"], ident_F_correct=m["ident_F_correct"],
            fold_status=m["fold_status"],
            model=os.path.basename(pdb) if pdb else "",
            model_len=mlen, model_len_expected=exp,
            model_len_ok=(int(mlen == exp) if (fold and exp != "") else ""),
            searched=(int(key in searched) if searched is not None else ""),
            conf_pct=f"{fold['conf_pct']:.0f}" if fold else "",
            conf_pct_exact=f"{fold['conf_pct']:.2f}" if fold else "",
            longest_conf_run=fold["longest_run"] if fold else "",
            mean_plddt=f"{fold['mean_plddt']:.0f}" if fold else "",
            foldrec_E=f"{c['E']:.1e}" if c else "NA",
            foldrec_3DiTM=f"{c['tm']:.2f}" if c else "NA",
            foldrec_fident=f"{c['fident']:.2f}" if c else "NA",
            foldrec_bits=f"{c['bits']:.1f}" if c else "NA",
            foldrec_alnlen=f"{c['alnlen']:.0f}" if c else "NA",
            foldrec_tlen=f"{c['tlen']:.0f}" if c else "NA",
            foldrec_target=c["target"] if c else "NA",
            foldrec_db=c["db"] if c else "NA",
            CALL=call))

    # ---- invariants that must hold on every run --------------------------------------
    bad = [r for r in rows if r["CALL"] in SEARCHED_CALLS and r["searched"] == 0]
    if bad:
        sys.exit(f"[call] FATAL: {len(bad)} loci carry a searched-CALL but were not in the "
                 f"query manifest: {[r['cand_id'] for r in bad][:5]}")
    badlen = [r for r in rows if r["model_len_ok"] == 0]
    if badlen:
        print(f"[call] WARNING: model_len != pep_len - n_stop_X for {len(badlen)} loci: "
              f"{[(r['cand_id'], r['model_len'], r['model_len_expected']) for r in badlen][:5]}")

    rows.sort(key=lambda r: (r["CALL"], r["label"]))
    write_tsv_crlf(a.out, rows, COLS)

    cnt = Counter(r["CALL"] for r in rows)
    print(f"[call] CALLs: {dict(cnt)}")
    scored = [r for r in rows if r["CALL"] in SEARCHED_CALLS]
    pos = [r for r in scored if r["CALL"] in ("STRUCT_RESCUE", "STRUCT_HIT")]
    ndist = len({r["dup_group"] for r in pos})
    print(f"[call] reached a real CALL: {len(scored)}/{len(rows)}; "
          f"headline {len(pos)} loci / {ndist} distinct objects; "
          f"not searched: {n_notsearched}")
    for r in rows:
        print(f"  {r['label']:<16} {r['CALL']:<30} conf={_dash(r['conf_pct']):>5} "
              f"run={_dash(r['longest_conf_run']):>5} E={r['foldrec_E']:>8} "
              f"TM={r['foldrec_3DiTM']:>5} fid={r['foldrec_fident']:>5} "
              f"{r['foldrec_target']}")
    print(f"[call] wrote {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
