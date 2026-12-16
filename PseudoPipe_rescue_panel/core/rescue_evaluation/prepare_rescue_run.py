#!/usr/bin/env python3
"""prepare_rescue_run.py -- the rescue folder's bookkeeping commands of the rescue chain (one file, argparse subcommands).

  register     [--freeze | --revise REASON | --verify]  the frozen settings register (md5 record in logs/register_md5.txt); verify = default
  build-inputs                                          the selector inputs: chr<N>/selector_inputs_<N>.tsv + loci_<N>.tsv
  forecast     --chr N [--write]                        the STOP-gate forecast keys RESCUE_FORECAST_TIER{A,B}_chr<N> (exact fraction)
  config       [--check | --get KEY]                    --check every scope.config path + every RESCUE_* path (the default), or print one key

Runs from any cwd as `python3 prepare_rescue_run.py <subcommand> [flags]`; everything comes from `C = config.load()` (RESCUE_CONFIG names the
file; RESCUE_CHR must be exported).
"""
import argparse
import datetime
import difflib
import glob
import hashlib
import os
import re
import shutil
import sys
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import config, intervals, seq, tsv                            # noqa: E402


# ====================================================================== register
# --freeze  : write md5(SETTINGS_REGISTER.md) + md5(rescue.config) + timestamp to logs/register_md5.txt (once; refuses to overwrite)
#             and ARCHIVE copies of both files to logs/register_revisions/rev1/ (the archive name equals the register revision number)
# --revise  : a guarded revision: diff the two working files against the latest archive rev<k>/; REFUSE unless every changed/added
#             rescue.config line matches ^RESCUE_FORECAST_TIER[AB]_chr and every changed/added SETTINGS_REGISTER.md line lies inside
#             the final `## Revisions` section; then archive rev<k+1>/ and append md5 records
# --verify  : exit 0 only if logs/register_md5.txt exists and both md5s match the MOST RECENT record (the chain and every evaluation job)
FORECAST_RE = re.compile(r"^RESCUE_FORECAST_TIER[AB]_chr[0-9XY]+=\d+\s*$")


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def now():
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


def register_paths(C):
    """(the two frozen files, logs/register_md5.txt, logs/register_revisions) of the rescue folder."""
    lane = C["RESCUE_LANE"]
    return [f"{lane}/SETTINGS_REGISTER.md", f"{lane}/rescue.config"], f"{lane}/logs/register_md5.txt", f"{lane}/logs/register_revisions"


def archive(files, arch, k):
    d = f"{arch}/rev{k}"
    os.makedirs(d, exist_ok=True)
    for p in files:
        shutil.copy2(p, f"{d}/{os.path.basename(p)}")
    return d


def latest_rev(arch):
    ks = [int(os.path.basename(d)[3:]) for d in glob.glob(f"{arch}/rev[0-9]*") if os.path.basename(d)[3:].isdigit()]
    return max(ks) if ks else 0


def revisions_section_lines(path):
    """The lines that lie inside the FINAL '## Revisions' section of the register (None when the section is missing)."""
    lines = open(path).read().splitlines()
    idx = [i for i, ln in enumerate(lines) if ln.strip() == "## Revisions"]
    if not idx:
        return None
    return lines[idx[-1]:]


def register_freeze(files, out, arch):
    if os.path.exists(out):
        sys.exit(f"[register] {out} exists -- the register is already frozen; refusing to overwrite")
    if revisions_section_lines(files[0]) is None:
        sys.exit("[register] SETTINGS_REGISTER.md must end with a literal '## Revisions' section (prepare_rescue_run.py register --revise accepts changes only there)")
    d = archive(files, arch, 1)
    with open(out, "w") as fh:
        fh.write(f"frozen_at\t{now()}\trevision 1; archived copies in {d}\n")
        for p in files:
            fh.write(f"md5\t{md5(p)}\t{p}\n")
        fh.write("note\tfrozen BEFORE the first fold/MSA job of this rescue folder was submitted; filter_peptides_for_folding.sbatch verifies these md5s before launching the structure steps\n")
    print(open(out).read())
    return 0


def register_revise(files, out, arch, reason):
    if not os.path.exists(out):
        sys.exit("[register] NOT FROZEN: --revise needs a freeze first")
    k = latest_rev(arch)
    if k < 1:
        sys.exit("[register] no archived revision to diff against")
    bad = []
    changed_any = False
    for p in files:
        old = open(f"{arch}/rev{k}/{os.path.basename(p)}").read().splitlines()
        new = open(p).read().splitlines()
        diff = [ln for ln in difflib.unified_diff(old, new, lineterm="", n=0) if ln[:1] in "+-" and not ln.startswith(("+++", "---"))]
        if diff:
            changed_any = True
        if p.endswith("rescue.config"):
            for ln in diff:
                if not FORECAST_RE.match(ln[1:]):
                    bad.append(f"rescue.config: {ln}")
        else:
            rev = revisions_section_lines(p)
            if rev is None:
                bad.append("SETTINGS_REGISTER.md: no '## Revisions' section")
            else:
                allowed = set(x.strip() for x in rev)
                old_rev = revisions_section_lines(f"{arch}/rev{k}/{os.path.basename(p)}") or []
                allowed_old = set(x.strip() for x in old_rev)
                for ln in diff:
                    s = ln[1:].strip()
                    if ln[0] == "+" and s not in allowed:
                        bad.append(f"SETTINGS_REGISTER.md added outside '## Revisions': {ln}")
                    if ln[0] == "-" and s not in allowed_old:
                        bad.append(f"SETTINGS_REGISTER.md removed outside '## Revisions': {ln}")
    if bad:
        print("\n".join(bad))
        sys.exit(f"[register] --revise REFUSED: {len(bad)} change(s) outside the allowed scope (forecast keys / '## Revisions')")
    if not changed_any:
        sys.exit("[register] --revise: nothing changed vs rev%d -- refusing an empty revision" % k)
    d = archive(files, arch, k + 1)
    with open(out, "a") as fh:
        fh.write(f"revised_at\t{now()}\trevision {k + 1}: {reason}; archived copies in {d}\n")
        for p in files:
            fh.write(f"md5\t{md5(p)}\t{p}\n")
    print(f"[register] revision {k + 1} recorded ({reason})")
    print(open(out).read())
    return 0


def register_verify(out):
    if not os.path.exists(out):
        sys.exit("[register] NOT FROZEN: logs/register_md5.txt missing -- refusing to launch the structure steps")
    bad, last, kind, note = 0, {}, {}, ""
    for ln in open(out):
        f = ln.rstrip("\n").split("\t")
        if f[0] in ("md5", "md5_postrun"):            # md5_postrun / postrun_revision_at: records of an earlier revision mode, still read
            last[f[2]], kind[f[2]] = f[1], f[0]       # the most recent record wins
        if f[0] == "postrun_revision_at":
            note = f"{f[1]}: {f[2]}"
    for path, m in last.items():
        ok = md5(path) == m
        bad += not ok
        print(f"[register] {'ok ' if ok else 'CHANGED'} {m} {path}" + ("   ** POST-RUN REVISION (not a freeze): " + note if kind[path] == "md5_postrun" else ""))
    return 1 if bad else 0


def cmd_register(a):
    files, out, arch = register_paths(config.load())
    if a.freeze:
        return register_freeze(files, out, arch)
    if a.revise is not None:
        return register_revise(files, out, arch, a.revise)
    return register_verify(out)


# ====================================================================== build-inputs
# Universe = the rows of the pool-D table (RESCUE_UNIVERSE) on the chromosome.  Locus = blind single-linkage merge of those
# candidate intervals at scope.config MERGE_GAP (intervals.merge_blind = the closure of the selector's grow_blind).
# Representative = max ident_F, then max coverage, then min cand_id.  Incumbent = the representative's pipeline parent.
# Output = the 16-column contract schema, VERBATIM:
#   locus_id cand_id chrom start end strand pipeline_parent_ensp coverage ident_F expect n_exons class_old repeat_frac tier locus_rep eligible
# LEAKAGE CONTRACT: only pipeline-available columns of the universe and of frontend_pass (READ_COLS_FRONTEND) are
# read -- never a gencode_* / any_pseudo / ensembl114 / in_v1 column -- and the file is asserted to carry no GENCODE-derived column
# name and no 'ENSG' string.  tier = 'M' and eligible = 1 for every row (pool D is marginal-to-v1; nothing makes a locus
# ineligible).  locus_id = DN<chrom>_<k:04d>, k by coordinate order over ALL pool-D loci of the chromosome.
INP_COLS = ["locus_id", "cand_id", "chrom", "start", "end", "strand", "pipeline_parent_ensp",
            "coverage", "ident_F", "expect", "n_exons", "class_old", "repeat_frac", "tier",
            "locus_rep", "eligible"]
LOCI_COLS = ["locus_id", "chrom", "merged_start", "merged_end", "n_members", "rep_cand_id", "members"]
READ_COLS_FRONTEND = ["cand_id", "coverage", "identity", "expect", "n_exons", "class_old",
                      "repeat_overlap_frac"]
BANNED = ("pseudogene", "gencode", "ensg", "truth", "correct_parent", "symbol", "biotype", "agrees")
BUILD_INPUTS_CMD = "python3 scripts/prepare_rescue_run.py build-inputs"        # the `# cmd:` provenance line of the inputs table


def build_loci(chrom, universe, fp, gap):
    """(input rows, locus rows) of one chromosome; values are copied verbatim from the universe / frontend_pass strings."""
    rows = [r for r in universe if seq.bare(r["chrom"]) == chrom]
    comps = intervals.merge_blind([(int(r["start"]), int(r["end"]), r) for r in rows], gap)
    out, loci = [], []
    for k, comp in enumerate(comps, 1):
        lid = f"DN{chrom}_{k:04d}"
        mem = [p for _, _, p in comp]
        for m in mem:
            f = fp[m["cand_id"]]
            m["_identF"], m["_cov"] = tsv.fnum(f["identity"], float("-inf")), tsv.fnum(f["coverage"], float("-inf"))
        rep = sorted(mem, key=lambda m: (-m["_identF"], -m["_cov"], m["cand_id"]))[0]
        ms, me = min(int(m["start"]) for m in mem), max(int(m["end"]) for m in mem)
        loci.append(dict(locus_id=lid, chrom=f"chr{chrom}", merged_start=ms, merged_end=me,
                         n_members=len(mem), rep_cand_id=rep["cand_id"],
                         members=";".join(sorted(m["cand_id"] for m in mem))))
        for m in sorted(mem, key=lambda m: (int(m["start"]), m["cand_id"])):
            f = fp[m["cand_id"]]
            assert m["parent_ensp"] == f["parent_ensp"], f"{m['cand_id']}: parent differs universe vs frontend_pass"
            out.append(dict(locus_id=lid, cand_id=m["cand_id"], chrom=m["chrom"], start=m["start"],
                            end=m["end"], strand=m["strand"], pipeline_parent_ensp=m["parent_ensp"],
                            coverage=f["coverage"], ident_F=f["identity"], expect=f["expect"],
                            n_exons=f["n_exons"], class_old=f["class_old"],
                            repeat_frac=f["repeat_overlap_frac"], tier="M",
                            locus_rep=int(m is rep), eligible=1))
    return out, loci


def leak_assert(path):
    lines = open(path).readlines()
    hdr = lines[1].rstrip("\n").split("\t")
    assert hdr == INP_COLS, f"inputs schema drift: {hdr}"
    bad = [c for c in hdr if any(b in c.lower() for b in BANNED)]
    assert not bad, f"GENCODE-derived column leaked into inputs: {bad}"
    assert "ENSG" not in "".join(lines), f"an ENSG string appears in {path}"


def cmd_build_inputs(a):
    C = config.load()
    gap = int(C["MERGE_GAP"])
    res = C["RESCUE_RESULTS"]
    universe = tsv.read_tsv(config.assert_allowed(C, C["RESCUE_UNIVERSE"]))
    fp = {}
    for r in tsv.read_tsv(C["RESCUE_FRONTEND_PASS"]):
        fp[r["cand_id"]] = {k: r[k] for k in READ_COLS_FRONTEND + ["parent_ensp"]}   # nothing else is kept
    summary = []
    for chrom in C.chromosomes():
        rows, loci = build_loci(chrom, universe, fp, gap)
        p = tsv.write_tsv(f"{res}/selector_inputs_{chrom}.tsv", rows, INP_COLS, comment=f"cmd: {BUILD_INPUTS_CMD}")
        leak_assert(p)
        tsv.write_tsv(f"{res}/loci_{chrom}.tsv", loci, LOCI_COLS)
        nrep = sum(r["locus_rep"] for r in rows)
        assert nrep == len(loci)
        summary.append(f"chr{chrom}: {len(rows)} candidates -> {len(loci)} loci "
                       f"({sum(1 for l in loci if l['n_members'] > 1)} multi-member) -> {p}")
    print("\n".join("[build-inputs] " + s for s in summary))
    print("[build-inputs] LEAKAGE CHECK: 16 contract columns, no GENCODE-derived column, zero ENSG strings -- asserted")
    return 0


# ====================================================================== forecast
# The STOP-gate forecast rule, instantiated per chromosome with the EXACT fraction:
#     forecast_A(N) = round(199/451 x n_loci_N)      forecast_B(N) = round(136/451 x n_loci_N)     (round half up)
# where n_loci_N = the chromosome's blind-merged pool-D loci (chrN/loci_N.tsv, written by build-inputs).
# Basis = the tier sizes measured on the calibration chromosome (199 / 136 of 451).
#   default: print the keys and VERIFY them against rescue.config if present (exit 1 on a mismatch or, without --write, if absent)
#   --write: append RESCUE_FORECAST_TIER{A,B}_chrN=<value> to rescue.config when absent (the caller then runs register --revise)
FA, FB, N0 = 199, 136, 451


def rhu(x):
    """round half up of an exact Fraction ('round(199/451 x n)'; never the decimal shorthand 0.441/0.302)."""
    return int((Decimal(x.numerator) / Decimal(x.denominator)).quantize(Decimal(1), rounding=ROUND_HALF_UP))


def cmd_forecast(a):
    C = config.load()
    lane = C["RESCUE_LANE"]
    loci = f"{lane}/chr{a.chr}/loci_{a.chr}.tsv"
    n = len(tsv.read_tsv(loci))
    fa, fb = rhu(Fraction(FA * n, N0)), rhu(Fraction(FB * n, N0))
    print(f"[forecast] chr{a.chr}: n_loci={n} -> forecast Tier A = round({FA}/{N0} x {n}) = {fa}; Tier B = round({FB}/{N0} x {n}) = {fb}")
    cfg = f"{lane}/rescue.config"
    have = {}
    for ln in open(cfg):
        s = ln.strip()
        for t in ("A", "B"):
            k = f"RESCUE_FORECAST_TIER{t}_chr{a.chr}="
            if s.startswith(k):
                have[t] = int(s[len(k):])
    want = {"A": fa, "B": fb}
    if have:
        bad = {t: (have[t], want[t]) for t in have if have[t] != want[t]}
        if bad or set(have) != {"A", "B"}:
            sys.exit(f"[forecast] MISMATCH vs rescue.config: present {have}, rule {want}")
        print(f"[forecast] rescue.config already carries chr{a.chr} keys {have}: verified against the rule")
        return 0
    if not a.write:
        sys.exit(f"[forecast] chr{a.chr} keys absent from rescue.config (run with --write, then prepare_rescue_run.py register --revise)")
    with open(cfg, "a") as fh:
        fh.write(f"RESCUE_FORECAST_TIERA_chr{a.chr}={fa}\nRESCUE_FORECAST_TIERB_chr{a.chr}={fb}\n")
    print(f"[forecast] appended RESCUE_FORECAST_TIERA_chr{a.chr}={fa} RESCUE_FORECAST_TIERB_chr{a.chr}={fb} to {cfg} (register it: prepare_rescue_run.py register --revise)")
    return 0


# ====================================================================== config
RUN_FILE_KEYS = {"pgene_gff": "RUN_PGENE_GFF_PATTERN", "pexon_gff": "RUN_PEXON_GFF_PATTERN",
                 "extended_gff": "RUN_EXTENDED_GFF_PATTERN", "extended_fa": "RUN_EXTENDED_FA_PATTERN"}


def check_scope_paths(C):
    """The scope.config half of `config --check`, read from the merged rescue.config + scope.config keys: for every chromosome in
    CHROMOSOMES the run directory (neither the run root nor the directory may resolve into FORBIDDEN_RUN_ROOTS), its four
    per-strand files, the genome FASTA (+ .fai) and the mmseqs hit table; every absolute FRONTEND_/TRUTH_/PROTEOME/GENCODE_/V1_
    value; the FORBIDDEN_RUN_ROOTS rule for the RUN_ROOT* keys.  One [ok]/[MISSING] line per path; returns the problem count."""
    bad = 0

    def ok(label, p):
        nonlocal bad
        exists = os.path.exists(p)
        bad += not exists
        print(f"  [{'ok' if exists else 'MISSING'}] {label}: {p}")

    print(f"[scope] {os.path.expandvars(C['_SOURCED'][0])}\n[scope] chromosomes: {' '.join(C.scope_chromosomes())}")
    for c in C.scope_chromosomes():
        root = config.assert_allowed(C, C.get(f"RUN_ROOT_chr{c}") or C["RUN_ROOT_DEFAULT"])
        d = config.assert_allowed(C, C["RUN_CHR_DIR_PATTERN"].format(run_root=root, chrom=c))
        ok(f"chr{c} production dir", d)
        for strand in ("plus", "minus"):
            for kind, key in RUN_FILE_KEYS.items():
                ok(f"chr{c}/{strand}/{kind}", os.path.join(d, C[key].format(strand=strand, chrom=c)))
        ok(f"chr{c} genome FASTA", C.genome_fa(c))
        ok(f"chr{c} genome FASTA .fai", C.genome_fa(c) + ".fai")
        ok(f"chr{c} mmseqs hits", C.mmseqs_hits(c))
    for k, v in C.items():
        if k.startswith(("FRONTEND_", "TRUTH_", "PROTEOME", "GENCODE_", "V1_")) and v.startswith("/") and "{" not in v:
            ok(k, v)
    for f in [os.path.realpath(p) for p in C.get("FORBIDDEN_RUN_ROOTS", "").split()]:
        for k, v in C.items():
            if k.startswith("RUN_ROOT") and v and (os.path.realpath(v) == f or os.path.realpath(v).startswith(f + os.sep)):
                bad += 1
                print(f"  [FORBIDDEN] {k}={v}")
    print(f"[scope] {'OK' if bad == 0 else f'{bad} PROBLEM(S)'}")
    return bad


def cmd_config(a):
    C = config.load()
    if a.get:
        print(C[a.get])
        return 0
    return 1 if check_scope_paths(C) + config.check(C) else 0      # both sections print; exit 1 when either has a problem


# ====================================================================== CLI
def main(argv=None):
    ap = argparse.ArgumentParser(prog="prepare_rescue_run.py", description="rescue folder bookkeeping of the rescue chain: register | build-inputs | forecast | config")
    sub = ap.add_subparsers(dest="subcommand", required=True, metavar="<subcommand>")

    r = sub.add_parser("register", help="the frozen register of SETTINGS_REGISTER.md + rescue.config (logs/register_md5.txt); no flag = --verify")
    g = r.add_mutually_exclusive_group()
    g.add_argument("--freeze", action="store_true", help="record both md5s once and archive rev1/ (refuses when already frozen)")
    g.add_argument("--revise", metavar="REASON", help="guarded revision: forecast keys / '## Revisions' lines only; archives rev<k+1>/")
    g.add_argument("--verify", action="store_true", help="exit 0 only if both md5s match the most recent record (the default)")
    r.set_defaults(func=cmd_register)

    b = sub.add_parser("build-inputs", help="write chr<N>/selector_inputs_<N>.tsv + loci_<N>.tsv for RESCUE_CHROMOSOMES")
    b.set_defaults(func=cmd_build_inputs)

    f = sub.add_parser("forecast", help="the STOP-gate forecast keys of one chromosome (verify, or --write when absent)")
    f.add_argument("--chr", required=True)
    f.add_argument("--write", action="store_true")
    f.set_defaults(func=cmd_forecast)

    c = sub.add_parser("config", help="--check every scope.config path + every RESCUE_* path (the default), or --get KEY")
    c.add_argument("--check", action="store_true")
    c.add_argument("--get", metavar="KEY")
    c.set_defaults(func=cmd_config)

    a = ap.parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    sys.exit(main())
