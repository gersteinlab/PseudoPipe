#!/usr/bin/env python3
"""Acceptance comparison of a package run against the production chr21 record (expected_chr21/ of the example bundle, installed under <run folder>/input/example_chr21/).
    compare_to_record.py <rescue folder> <expected_dir> <tag> <chr>   (bin/genResults.sh --compare)
The record keeps the file names of the production run; the run is read under the package's names (RUN_FILE below maps
record file -> run file, and the report lists both).
Why the comparison is not byte-identity: TFASTY (FASTA36) estimates E-values from shuffled sequences with an unfixed seed, so
an identical re-run reports different E-values for the same alignments (chr21, 2026-12-09: only 1.5 % identical; 5-95 % of
the log10 ratios within [-1.6, +2.2]) and 4 % of the alignments change side of the E-value cutoffs of stages 10-11. Everything
from stage 10 onward therefore drifts by a few percent between identical runs. The comparison has three parts:
  EXACT     stages 0-6 (MMseqs2 hit count, extended windows), which are deterministic given the same inputs;
  TOLERANCE stage-14 final genes, front-end rows, loci, Tier A, folded peptides, CALL rows: within +-10 % of the record, plus
            the fraction of the record's items recovered by the run (reported; advisory floor);
  BAND      the CALL stage on the peptides shared by run and record (same parent and identical peptide sequence):
            DISORDERED +-8, FOLDABLE_NO_HIT +-8, positives +-4 (scaled to the shared set), >= 75 % of the record's
            STRUCT_RESCUE objects positive, no record DISORDERED -> STRUCT_RESCUE at 3Di-TM >= 0.70.
Joins use coordinates and (parent_ensp, full peptide sequence), never cand_id (renumbered per build) or jobnames.
Writes <rescue folder>/results/compare_<tag>_chr<N>.md (= <run folder>/results/); exit 0 = PASS (every EXACT and TOLERANCE check), advisory items never fail."""
import collections, csv, json, os, sys

lane, exp, tag, ch = sys.argv[1:5]
tfasty = os.environ.get("Pseudopipe_rescue_TFASTY_OUT", ""); seed = os.environ.get("Pseudopipe_rescue_SEED_OUT", "")
R, nfail, nadv = [], 0, 0
# record file (expected_chr21/, production names) -> the run's file (relative to <rescue folder>, package names); only the files compared
RUN_FILE = {
    f"frontend_pass_gw.chr{ch}.tsv": "frontend/results/frontend_pass.tsv",
    f"poolD_gw.chr{ch}.tsv": "frontend/results/poolD.tsv",
    f"denovo_loci_{ch}.tsv": f"chr{ch}/loci_{ch}.tsv",
    "phaseF_objects_run.tsv": f"chr{ch}/objects.tsv",
    "od18_run.tsv": f"chr{ch}/cds_guard.tsv",
    "peptides_fold.fa": f"chr{ch}/structure/pep/peptides_fold.fa",
    "calls_A.tsv": f"chr{ch}/structure/calls.tsv",
    "reconcile_A.txt": f"chr{ch}/structure/logs/reconcile.txt",
}
run_file = lambda record_name: f"{lane}/{RUN_FILE[record_name]}"


def tsv(p):
    if not os.path.exists(p): return []
    with open(p) as fh:
        rows = list(csv.DictReader((l for l in fh if not l.startswith("# ")), delimiter="\t"))
    return [{k: (v.rstrip("\r") if isinstance(v, str) else v) for k, v in r.items()} for r in rows]


def check(kind, name, ok, detail):
    global nfail, nadv
    # EXACT / TOLERANCE / BAND are all enforced (a failed BAND fails the verdict); INFO is informational only.
    status = "PASS" if ok else ("ADVISORY" if kind == "INFO" else "FAIL")
    if not ok:
        if kind == "INFO": nadv += 1
        else: nfail += 1
    R.append(f"| {kind} | {name} | {status} | {detail} |"); print(f"[compare] {status:8s} {kind:9s} {name}: {detail}")


def within(new, ref, frac=0.10):
    return ref == 0 or abs(new - ref) <= frac * ref


def pct(new, ref):
    return f"{new} vs {ref} ({(100.0 * (new - ref) / ref):+.1f} %)" if ref else f"{new} vs {ref}"


def final_genes(p):
    if not os.path.exists(p): return None
    lines = open(p).read().splitlines()
    for i, l in enumerate(lines):
        if l.startswith("TOTALS:"):
            for m in lines[i + 1:i + 4]:
                if "Final Genes" in m: return int(m.split()[2])
    return None


def fasta(p):
    out, k = {}, None
    if not os.path.exists(p): return out
    for ln in open(p):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            parts = ln[1:].split()[0].split("__"); k = parts[1] if len(parts) >= 3 else ln[1:]; out[(k, ln[1:].split()[0])] = ""
        elif k: out[list(out)[-1]] += ln.strip()
    return {(ensp, seq): job for (ensp, job), seq in out.items()}   # (parent, sequence) -> jobname


def overlap_frac(ref_iv, run_iv):
    """fraction of reference intervals overlapped by any run interval (same chromosome, 1-based inclusive)"""
    run = sorted(run_iv); hit = 0
    import bisect
    starts = [s for s, e in run]
    for s, e in ref_iv:
        i = bisect.bisect_right(starts, e)
        if any(rs <= e and re >= s for rs, re in run[max(0, i - 50):i]): hit += 1
    return hit / len(ref_iv) if ref_iv else 1.0


R.append("| kind | check | result | detail |"); R.append("|---|---|---|---|")
def finish():   # write the report and exit; also called early when the record itself is missing
    global verdict
    verdict = "PASS" if nfail == 0 else "FAIL"
    os.makedirs(f"{lane}/results", exist_ok=True)
    with open(f"{lane}/results/compare_{tag}_chr{ch}.md", "w") as o:
        o.write(f"# Acceptance comparison -- run tag {tag}, chr{ch} vs the production record\n\nVerdict: **{verdict}** ({nfail} failed EXACT/TOLERANCE/BAND checks, {nadv} informational notes)\n\n")
        o.write("Stages 0-6 are compared exactly. From stage 10 onward TFASTY's shuffle-based E-values make identical runs differ by a few percent "
                "(TFASTY's shuffled-sequence E-value statistics have no fixed seed), so those stages are compared within +-10 % with the record's recovery fraction reported, and the CALL "
                "stage within enforced bands on the peptides both runs folded (every EXACT, TOLERANCE and BAND row must pass).\n\n")
        o.write("Files compared (the record keeps the production run's file names; the run is read under the package's names):\n\n"
                "| record file (expected_chr21/) | run file (output/rescue/) |\n|---|---|\n")
        for k, v in RUN_FILE.items(): o.write(f"| `{k}` | `{v}` |\n")
        o.write("\n" + "\n".join(R) + "\n")
    print(f"[compare] VERDICT {verdict} -> {lane}/results/compare_{tag}_chr{ch}.md")
    sys.exit(0 if nfail == 0 else 1)


# ---- required inputs: the record files and the run trees must exist (a missing file is a FAIL, never a silent skip)
REQ = [f"{exp}/seed_summary.chr{ch}.json", f"{exp}/run_metrics.chr{ch}.txt", f"{exp}/frontend_pass_gw.chr{ch}.tsv", f"{exp}/poolD_gw.chr{ch}.tsv", f"{exp}/denovo_loci_{ch}.tsv",
       f"{exp}/phaseF_objects_run.tsv", f"{exp}/peptides_fold.fa", f"{exp}/od18_run.tsv", f"{exp}/calls_A.tsv"]
missing = [p for p in REQ if not os.path.exists(p)]
check("EXACT", "record files present (expected_chr21 of the example bundle)", not missing, f"missing {len(missing)}: {missing[:3]}" if missing else f"{len(REQ)} files")
if missing:
    R.append(""); R.append(f"The production record is incomplete at `{exp}` (Step 3 installs it from the example bundle, `expected_chr21/`); the comparison stops here.")
    finish()
check("EXACT", "run trees named (Pseudopipe_rescue_SEED_OUT, Pseudopipe_rescue_TFASTY_OUT, rescue folder)", bool(seed) and bool(tfasty) and os.path.isdir(lane), f"seed={seed or 'unset'} tfasty={tfasty or 'unset'} rescue={lane}")
# ---- EXACT: stages 0-6
sj = json.load(open(f"{seed}/downstream/evalue_1e-04_recovered/summary.json")) if seed and os.path.exists(f"{seed}/downstream/evalue_1e-04_recovered/summary.json") else {}
se = json.load(open(f"{exp}/seed_summary.chr{ch}.json")) if os.path.exists(f"{exp}/seed_summary.chr{ch}.json") else {}
a, b = sj.get(ch, {}), se.get(ch, {})
check("EXACT", "seed + stages 0-6 (hits_total, extended_P, extended_M)", bool(a) and all(a.get(k) == b.get(k) for k in ("hits_total", "extended_P", "extended_M")),
      f"run {a.get('hits_total')}/{a.get('extended_P')}/{a.get('extended_M')} vs record {b.get('hits_total')}/{b.get('extended_P')}/{b.get('extended_M')}")
# ---- TOLERANCE: stage 14
fg_new = final_genes(f"{tfasty}/chr{ch}/run_metrics.txt") if tfasty else None; fg_exp = final_genes(f"{exp}/run_metrics.chr{ch}.txt")
check("TOLERANCE", "stage-14 Final Genes within +-10 %", fg_new is not None and within(fg_new, fg_exp), pct(fg_new or 0, fg_exp or 0))
# ---- TOLERANCE: front end
K5 = ("chrom", "start", "end", "strand", "parent_ensp")
for name, record_name in (("frontend_pass", f"frontend_pass_gw.chr{ch}.tsv"), ("poolD", f"poolD_gw.chr{ch}.tsv")):
    new = {tuple(r[k] for k in K5) for r in tsv(run_file(record_name)) if r["chrom"] == f"chr{ch}"}
    ref = {tuple(r[k] for k in K5) for r in tsv(f"{exp}/{record_name}")}
    rec = len(new & ref) / len(ref) if ref else 1.0
    check("TOLERANCE", f"front end {name} rows within +-10 %", bool(new) and within(len(new), len(ref)), f"{pct(len(new), len(ref))}; record rows recovered {100*rec:.1f} %")
# ---- TOLERANCE: loci
ln_ = tsv(run_file(f"denovo_loci_{ch}.tsv")); le = tsv(f"{exp}/denovo_loci_{ch}.tsv")
iv = lambda rows: [(int(r["merged_start"]), int(r["merged_end"])) for r in rows]
check("TOLERANCE", "loci within +-10 %", bool(ln_) and within(len(ln_), len(le)), f"{pct(len(ln_), len(le))}; record loci overlapped by a run locus {100*overlap_frac(iv(le), iv(ln_)):.1f} %")
# ---- TOLERANCE: evaluation tiers and folded peptides
on = tsv(run_file("phaseF_objects_run.tsv")); oe = tsv(f"{exp}/phaseF_objects_run.tsv")
ta_n = sum(1 for r in on if r.get("tier") == "A"); ta_e = sum(1 for r in oe if r.get("tier") == "A")
check("TOLERANCE", "Tier A loci within +-10 %", bool(on) and within(ta_n, ta_e), pct(ta_n, ta_e))
fn = fasta(run_file("peptides_fold.fa")); fe = fasta(f"{exp}/peptides_fold.fa")
shared = set(fn) & set(fe)
check("TOLERANCE", "folded peptides within +-10 %", bool(fn) and within(len(fn), len(fe)), f"{pct(len(fn), len(fe))}; record peptides (parent, sequence) present in the run {len(shared)} ({100*len(shared)/len(fe):.1f} %)")
# ---- INFO: OD-18 parent-CDS guard
dn = tsv(run_file("od18_run.tsv")); de = tsv(f"{exp}/od18_run.tsv")
rm_n = sum(1 for r in dn if r.get("od18_removed") == "1"); rm_e = sum(1 for r in de if r.get("od18_removed") == "1")
check("INFO", "OD-18 removals", True, f"run {rm_n} of {len(dn)} Tier-A rows; record {rm_e} of {len(de)}")
# ---- TOLERANCE: within-run reconcile and CALL rows
rec = run_file("reconcile_A.txt"); rec_ok = os.path.exists(rec) and "OK name-for-name" in open(rec).read()
cn = tsv(run_file("calls_A.tsv")); ce = tsv(f"{exp}/calls_A.tsv")
check("TOLERANCE", "fold reconcile OK and CALL rows within +-10 %", rec_ok and within(len(cn), len(ce)), f"reconcile {'OK' if rec_ok else 'missing/failed'}; CALL rows {pct(len(cn), len(ce))}")
# ---- BAND: CALL stage on the shared peptides
if cn and shared:
    POS = ("STRUCT_RESCUE", "STRUCT_HIT")
    seq_n = {job: key for key, job in fn.items()}; seq_e = {job: key for key, job in fe.items()}
    cn_by = {seq_n.get(r["jobname"]): r for r in cn if seq_n.get(r["jobname"]) in shared}
    ce_by = {seq_e.get(r["jobname"]): r for r in ce if seq_e.get(r["jobname"]) in shared}
    # join cardinality, stated explicitly: identical peptides at several loci give several CALL rows per (parent, peptide) key;
    # the bands use one row per key, so within-key CALL disagreement (same peptide, different call) is counted and reported.
    def dups(rows, seqmap):
        by = collections.defaultdict(list)
        for r in rows:
            k = seqmap.get(r["jobname"])
            if k in shared: by[k].append(r["CALL"])
        multi = {k: v for k, v in by.items() if len(v) > 1}
        return sum(len(v) - 1 for v in multi.values()), sum(1 for v in multi.values() if len(set(v)) > 1)
    dn_extra, dn_dis = dups(cn, seq_n); de_extra, de_dis = dups(ce, seq_e)
    check("INFO", "join cardinality (CALL rows per shared (parent, peptide) key)", True,
          f"extra rows on repeated keys: run {dn_extra}, record {de_extra}; keys whose rows disagree on CALL: run {dn_dis}, record {de_dis}; the bands use one row per key")
    check("BAND", "repeated-key CALL disagreement (same peptide, different CALL) at most 2 keys per side", dn_dis <= 2 and de_dis <= 2, f"run {dn_dis}, record {de_dis}")
    keys = sorted(set(cn_by) & set(ce_by)); scale = len(keys) / len(ce) if ce else 1.0
    check("TOLERANCE", "shared peptides >= 50 % of the record's CALL rows (basis for the CALL bands)", len(keys) >= 0.5 * len(ce), f"{len(keys)} shared of {len(ce)} record rows")
    dn_ = collections.Counter(cn_by[k]["CALL"] for k in keys); de_ = collections.Counter(ce_by[k]["CALL"] for k in keys)
    pos_n = sum(dn_[c] for c in POS); pos_e = sum(de_[c] for c in POS)
    check("BAND", f"DISORDERED within +-{max(1, round(8*scale))} on {len(keys)} shared objects", abs(dn_["DISORDERED"] - de_["DISORDERED"]) <= max(1, round(8 * scale)), f"run {dn_['DISORDERED']} vs record {de_['DISORDERED']}")
    check("BAND", f"FOLDABLE_NO_HIT within +-{max(1, round(8*scale))}", abs(dn_["FOLDABLE_NO_HIT"] - de_["FOLDABLE_NO_HIT"]) <= max(1, round(8 * scale)), f"run {dn_['FOLDABLE_NO_HIT']} vs record {de_['FOLDABLE_NO_HIT']}")
    check("BAND", f"positives within +-{max(1, round(4*scale))}", abs(pos_n - pos_e) <= max(1, round(4 * scale)), f"run {pos_n} ({dn_['STRUCT_RESCUE']}+{dn_['STRUCT_HIT']}) vs record {pos_e} ({de_['STRUCT_RESCUE']}+{de_['STRUCT_HIT']})")
    ref_sr = [k for k in keys if ce_by[k]["CALL"] == "STRUCT_RESCUE"]; hit = sum(1 for k in ref_sr if cn_by[k]["CALL"] in POS)
    check("BAND", "record STRUCT_RESCUE objects positive in the run (>= 75 %)", not ref_sr or hit >= 0.75 * len(ref_sr), f"{hit} of {len(ref_sr)}")
    bad = [k for k in keys if ce_by[k]["CALL"] == "DISORDERED" and cn_by[k]["CALL"] == "STRUCT_RESCUE" and float(cn_by[k].get("foldrec_3DiTM") or 0) >= 0.70]
    check("BAND", "no record DISORDERED -> STRUCT_RESCUE at 3Di-TM >= 0.70", not bad, f"{len(bad)}")
    agree = sum(1 for k in keys if cn_by[k]["CALL"] == ce_by[k]["CALL"])
    check("INFO", "CALL agreement on shared objects", True, f"{agree} of {len(keys)} ({100*agree/len(keys):.1f} %)")
    flips = [(k, ce_by[k]["CALL"], cn_by[k]["CALL"], cn_by[k].get("mean_plddt"), cn_by[k].get("foldrec_E"), cn_by[k].get("foldrec_3DiTM")) for k in keys if ce_by[k]["CALL"] != cn_by[k]["CALL"]]
    R.append(""); R.append(f"CALL flips on the shared objects: {len(flips)} of {len(keys)}"); R.append("")
    if flips:
        R.append("| parent_ensp | peptide | record CALL | run CALL | mean pLDDT | E | 3Di-TM |"); R.append("|---|---|---|---|---|---|---|")
        for k, a_, b_, p, e, t in flips: R.append(f"| {k[0]} | {k[1][:12]}... ({len(k[1])} aa) | {a_} | {b_} | {p} | {e} | {t} |")
    new_pos = sum(1 for r in cn if r["CALL"] in POS); rec_pos = sum(1 for r in ce if r["CALL"] in POS)
    check("INFO", "positives in the whole run vs the whole record", True, f"run {new_pos} of {len(cn)} CALLs; record {rec_pos} of {len(ce)}")
else:
    check("TOLERANCE", "CALL stage comparison possible", False, "no structure/calls.tsv in the run, or no (parent, peptide) shared with the record: the CALL bands could not be evaluated")
finish()
