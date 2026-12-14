#!/usr/bin/env python3
"""Object evaluation of the rescue chain: the EVALUATION (Gate S, Gate P, the object per locus, the pre-fold filter F15, the
fold tiers) and the OD-18 parent-CDS guard, in one file.

  python3 filter_peptides_for_folding.py gates [--scope run]
        every chromosome of RESCUE_CHROMOSOMES -> results/chr<N>/objects.tsv (54 columns), results/chr<N>/gateS_blocked.tsv,
        results/chr<N>/structure/pep/{peptide_metrics.tsv,peptides_fold.fa} (the Tier A objects = F15: one peptide per locus,
        the locus's own GeneWise peptide).  Exit 3 = STOP gate (a tier in RESCUE_STOP_TIERS passes more than RESCUE_STOP_FACTOR x
        its forecast; the chain halts).
  python3 filter_peptides_for_folding.py cds-guard [--scope run]
        the OD-18 parent-CDS guard PER LOCUS: reads the fold manifest `evaluate` wrote (always from the *.before_cds_guard backups
        once they exist: idempotent), computes CDS overlap of the object footprint against the protein-coding exon mask (CDS lines
        of the scope GTF, gene_type protein_coding; cached per chromosome set under RESCUE_CDS_CACHE) and the TFASTY features of
        the parent on the footprint, logs every decision to results/chr<N>/cds_guard.tsv (23 columns) and rewrites both manifest
        files (header-only when nothing survives).

Config: C = utils.config.load() (RESCUE_CONFIG names the file; RESCUE_CHR sets the chromosome).  Reads ONLY prediction-side
files: results/chr<N>/selector_inputs_<N>.tsv, the selector's selection / genewise / pep.fa, the cap-binding list, the fold
manifest.  NO GENCODE *pseudogene* annotation is read; the CDS mask is the gene annotation the front end already uses.

Rules (values from rescue.config, never typed):
  selection  primary selection row = rule bits / gate anyfam2 / margin 0 (selector_config.json 'selection')
  Gate S     a CHANGED parent (challenger) is accepted only if its peptide is >= RESCUE_GATE_S_MIN_AA AND >= RESCUE_GATE_S_FRAC x
             the incumbent's peptide (incumbent's best gated block; no block = 0 aa); otherwise the incumbent (its ENSP/block/bits/
             peptide as the selector scored it on the SAME window) is kept.  Every blocked swap is logged with both picks.
  Gate P     a CHANGED parent is ALSO rejected when the winner is PROMISCUOUS -- its gene wins >= RESCUE_GATE_P_MIN_SWAPS selector
             swaps among the loci of the same chromosome's pool (selector-level `changed`, before any gate) -- AND the winner's
             identity (utils.align.identity: peptide vs parent protein) is < RESCUE_GATE_P_MAX_IDENT.
  object     the FINAL parent's GeneWise peptide on the selection window (column value W-SEL), block = the block the selector
             scored; its bits are the filter's bits.  A '-pep' abort on the winner (note pep_crash_sum_only) = NO object.
  F15        pep >= RESCUE_TIERA_MIN_AA & bits >= RESCUE_BITS_MIN -> Tier A; RESCUE_TIERB_MIN_AA <= pep < Tier A & bits >=
             RESCUE_BITS_MIN -> Tier B; F16 flag = pep >= RESCUE_F16_MIN_AA; hard bounds Tier B min <= pep <= RESCUE_PEP_MAX_AA.
             coverage is NEVER read.  dedupe by sha1(peptide): byte-identical objects are folded ONCE (first locus in coordinate
             order is the fold representative; the others point at its jobname).
  OD-18      an object is REMOVED iff object_in_parent_gene == 1 AND n_stops == 0 AND n_shifts == 0 AND ident_w >
             RESCUE_OD18_MAX_IDENT; objects overlapping the parent's CDS but carrying disabling mutations or lower identity are
             RETAINED.  Removal is PER LOCUS: a peptide shared by several loci stays in peptides_fold.fa while any carrier
             survives.  tfasty36 runs with deterministic statistics (`-z 3`, utils.align; PPR_FASTA_STATS= gives the legacy
             shuffled statistics).
"""
import argparse
import collections
import json
import os
import re
import shutil
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import config                                                 # noqa: E402
from utils.align import identity, od18_rule, tfasty_features             # noqa: E402
from utils.intervals import Bed                                          # noqa: E402
from utils.seq import jobname, read_fasta, sha1_8                        # noqa: E402
from utils.tsv import read_tsv, write_tsv                                # noqa: E402

# the promiscuous-parent / KRAB-ZNF name patterns (reporting only; never a filter)
PROMISCUOUS = re.compile(r"^(ZNF\d|ZFP\d|ZKSCAN|ZSCAN|L1TD1$|LINE|HERV|MER\d|POTE|TIGD\d|PGBD\d|"
                         r"HARBI\d|SETMAR$|RTL\d|PEG10$|LTR)")
KRAB_ZNF = re.compile(r"^(ZNF\d|ZFP\d|ZKSCAN|ZSCAN)")

# the tables' `arm` column keeps its value (one peptide set per chromosome; the column stays so that the tables are unchanged)
ARM_COL = "A"

# the peptide_metrics schema (the fold manifest; assign_structure_calls.py reads it)
PM_COLS = ["label", "cand_id", "chrom", "start", "end", "strand", "parent_ensp", "gw_status", "gw_bits",
           "pep_len", "n_stop_X", "pep_sha1", "jobname", "in_locus_frac", "locus_covered_frac",
           "coverage_correct", "ident_F_correct", "fold_status", "scope", "tier", "f16", "object",
           "final_gene", "outcome", "is_fold_rep", "pred_start", "pred_end", "gw_strand"]

OBJECT_COLS = ["scope", "locus_id", "chrom", "merged_start", "merged_end", "locus_bp", "window_bp", "cap_binds",
               "strand", "rep_cand_id", "n_members", "incumbent_ensp_pipeline", "incumbent_gene", "incumbent_sel_ensp",
               "incumbent_bits", "incumbent_pep_len", "selector_gene", "selector_ensp", "selector_bits",
               "selector_pep_len", "selector_changed", "selector_abstain", "fam_lifted", "n_genes_scored",
               "runner_up_gene", "winner_swap_wins", "winner_identity", "outcome", "final_gene", "final_ensp", "final_block",
               "parent_len_aa", "gw_bits", "gw_note", "in_locus_frac", "locus_covered_frac", "win_start", "win_end",
               "pred_start", "pred_end", "gw_strand", "pep_len", "n_stop_X", "pep_sha1", "fold_status", "no_object_reason",
               "tier", "f16", "jobname", "is_fold_rep", "krab_znf", "promiscuous_name", "n_loci_same_parent_gene", "peptide"]

BLOCKED_COLS = ["scope", "locus_id", "rep_cand_id", "challenger_gene", "challenger_ensp", "challenger_bits",
                "challenger_pep_len", "incumbent_gene", "incumbent_ensp", "incumbent_bits", "incumbent_pep_len",
                "winner_swap_wins", "winner_identity", "blocked_by", "rule"]

OD18_COLS = ["scope", "arm", "label", "locus_id", "cand_id", "chrom", "footprint", "parent_gene", "parent_ensp", "pep_len",
             "jobname", "object_in_parent_gene", "cds_overlap_object", "cds_genes", "ident_w", "n_stops", "n_shifts", "n_gaps",
             "ident_F_obj", "n_frag_obj", "tfasty_status", "od18_removed", "od18_reason"]


def ival(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return 0


def fval(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


# ====================================================================== evaluate
def evaluate(C, scope):
    res = C["RESCUE_RESULTS"]
    cfg = json.load(open(C["RESCUE_SELECTOR_CONFIG"]))
    gap, pad = cfg["locus_definition"]["merge_gap"], cfg["genewise"]["pad"]
    rule, gate, margin = cfg["selection"]["rule"], cfg["selection"]["gate"], float(cfg["selection"]["margin"])
    units = [(c, f"chr{c}", f"{res}/selector", f"{res}/selector_inputs_{c}.tsv") for c in C.chromosomes()]
    S_MIN, S_FRAC = C.i("RESCUE_GATE_S_MIN_AA"), C.f("RESCUE_GATE_S_FRAC")
    BITS, A_MIN, B_MIN = C.f("RESCUE_BITS_MIN"), C.i("RESCUE_TIERA_MIN_AA"), C.i("RESCUE_TIERB_MIN_AA")
    F16, PMAX = C.i("RESCUE_F16_MIN_AA"), C.i("RESCUE_PEP_MAX_AA")
    gate_s_on = C["RESCUE_GATE_S"] == "ON"
    gate_p_on = C.get("RESCUE_GATE_P", "OFF") == "ON"
    P_MIN, P_MAXID = C.i("RESCUE_GATE_P_MIN_SWAPS"), C.f("RESCUE_GATE_P_MAX_IDENT")
    prot = read_fasta(C["PROTEOME_FA"]) if gate_p_on else {}
    # selector-level swap wins per gene, per chromosome of the RUN (before any gate)
    run_wins = {}
    for c in C.chromosomes():
        sp = f"{res}/selector/results/selection_PRIMARY_M_chr{c}_pad{pad}.tsv"
        run_wins[c] = collections.Counter(
            r["selected_gene"] for r in read_tsv(sp)
            if r["rule"] == rule and r["gate"] == gate and float(r["margin"]) == margin and r["changed"] == "1")

    rows, blocked_log, warnings = [], [], []
    for unit, tag, sdir, inputs in units:
        ht = f"M_{tag}_b{gap}"
        sel = [r for r in read_tsv(f"{sdir}/results/selection_PRIMARY_M_{tag}_pad{pad}.tsv")
               if r["rule"] == rule and r["gate"] == gate and float(r["margin"]) == margin]
        gw = {}
        for r in read_tsv(f"{sdir}/results/genewise_{ht}_pad{pad}.tsv"):
            if r.get("block", "") != "":
                gw[(r["locus_id"], r["query_ensp"], r["block"])] = r
        pep = read_fasta(f"{sdir}/results/genewise_{ht}_pad{pad}.pep.fa")
        capf = f"{sdir}/results/cap_binding_loci_{ht}.txt"
        cap = {x.strip() for x in open(capf)} if os.path.exists(capf) else set()
        inp = read_tsv(inputs)
        rep = {r["locus_id"]: r for r in inp if r["locus_rep"] == "1"}
        nmem = collections.Counter(r["locus_id"] for r in inp)
        sel_by = {r["locus_id"]: r for r in sel}
        assert len(sel_by) == len(sel), "duplicate primary rows"
        missing = sorted(set(rep) - set(sel_by))
        for lid in sorted(rep):
            rp = rep[lid]
            base = dict(scope=unit, locus_id=lid, chrom=rp["chrom"], rep_cand_id=rp["cand_id"],
                        n_members=nmem[lid], strand=rp["strand"],
                        incumbent_ensp_pipeline=rp["pipeline_parent_ensp"], cap_binds=int(lid in cap))
            s = sel_by.get(lid)
            if s is None:
                rows.append(dict(base, outcome="no_selector_row", fold_status="no_peptide",
                                 no_object_reason="NO_SELECTOR_ROW"))
                continue
            base.update(merged_start=s["start"], merged_end=s["end"], locus_bp=s["locus_bp"],
                        window_bp=s["window_bp"], incumbent_gene=s["incumbent_gene"],
                        selector_gene=s["selected_gene"], selector_ensp=s["selected_ensp"],
                        selector_bits=s["selected_bits"], selector_pep_len=s["selected_pep_len"],
                        selector_changed=s["changed"], selector_abstain=s["abstain"],
                        fam_lifted=s["fam_lifted"], n_genes_scored=s["n_genes_scored"],
                        incumbent_sel_ensp=s["incumbent_sel_ensp"], incumbent_bits=s["incumbent_bits"],
                        incumbent_pep_len=s["incumbent_pep_len"], runner_up_gene=s["runner_up_gene"])
            changed, abstain = s["changed"] == "1", s["abstain"] == "1"
            fin = dict(gene=s["selected_gene"], ensp=s["selected_ensp"], block=s["selected_block"],
                       bits=s["selected_bits"], note=s["selected_note"], fpl=s["selected_frac_pred_in_locus"],
                       flc=s["selected_frac_locus_covered"])
            outcome = "abstained" if abstain else ("changed" if changed else "kept")
            win_ident, n_wins = float("nan"), 0
            if changed:
                n_wins = run_wins[unit][s["selected_gene"]]
                if gate_p_on:
                    win_ident = identity(pep.get(f"{lid}|{s['selected_ensp']}|{s['selected_block']}", ""),
                                         prot.get(s["selected_ensp"], ""))
            base.update(winner_swap_wins=n_wins, winner_identity=("" if win_ident != win_ident else f"{win_ident:.4f}"))
            if changed and (gate_s_on or gate_p_on):
                ch, inc = ival(s["selected_pep_len"]), ival(s["incumbent_pep_len"])
                ok_s = (not gate_s_on) or (ch >= S_MIN and ch >= S_FRAC * inc)
                ok_p = (not gate_p_on) or not (n_wins >= P_MIN and win_ident < P_MAXID)
                ok = ok_s and ok_p
                if not ok:
                    outcome = "blocked_gate" + ("S" if not ok_s else "") + ("P" if not ok_p else "")
                    blocked_log.append(dict(scope=unit, locus_id=lid, rep_cand_id=rp["cand_id"],
                                            challenger_gene=s["selected_gene"], challenger_ensp=s["selected_ensp"],
                                            challenger_bits=s["selected_bits"], challenger_pep_len=ch,
                                            incumbent_gene=s["incumbent_gene"], incumbent_ensp=s["incumbent_sel_ensp"],
                                            incumbent_bits=s["incumbent_bits"], incumbent_pep_len=inc,
                                            winner_swap_wins=n_wins, winner_identity=base["winner_identity"],
                                            blocked_by=outcome.replace("blocked_gate", ""),
                                            rule=f"S: challenger pep >= {S_MIN} AND >= {S_FRAC} x incumbent pep; "
                                                 f"P: NOT (gene swap wins >= {P_MIN} AND identity < {P_MAXID})"))
                    ib = gw.get((lid, s["incumbent_sel_ensp"], s["incumbent_block"]), {})
                    fin = dict(gene=s["incumbent_gene"], ensp=s["incumbent_sel_ensp"], block=s["incumbent_block"],
                               bits=s["incumbent_bits"], note=ib.get("note", ""),
                               fpl=s["incumbent_frac_pred_in_locus"], flc=s["incumbent_frac_locus_covered"])
            g = gw.get((lid, fin["ensp"], fin["block"]), {})
            p = pep.get(f"{lid}|{fin['ensp']}|{fin['block']}", "") if fin["ensp"] else ""
            if g:
                assert g["bits"] == fin["bits"], f"{lid}: bits mismatch selection vs genewise block"
                assert ival(g["pep_len"]) == len(p), f"{lid}: pep_len mismatch"
            bits = fval(fin["bits"])
            row = dict(base, outcome=outcome, final_gene=fin["gene"], final_ensp=fin["ensp"],
                       final_block=fin["block"], gw_bits=fin["bits"], gw_note=fin["note"],
                       in_locus_frac=fin["fpl"], locus_covered_frac=fin["flc"],
                       parent_len_aa=g.get("plen", ""), win_start=g.get("win_start", ""),
                       win_end=g.get("win_end", ""), pred_start=g.get("pred_start", ""),
                       pred_end=g.get("pred_end", ""), gw_strand=g.get("gw_strand", ""),
                       pep_len=len(p), n_stop_X=p.count("X"), pep_sha1=(sha1_8(p) if p else ""),
                       peptide=p, krab_znf=int(bool(KRAB_ZNF.match(fin["gene"] or ""))),
                       promiscuous_name=int(bool(PROMISCUOUS.match(fin["gene"] or ""))))
            if not p:
                row["fold_status"] = "no_peptide"
                row["no_object_reason"] = ("NO_PEPTIDE(abstain_no_block)" if abstain else
                                           "NO_PEPTIDE(pep_abort)" if fin["note"] == "pep_crash_sum_only" else
                                           "NO_PEPTIDE(no_block)")
            elif len(p) < B_MIN:
                row["fold_status"] = "too_short"
            elif len(p) > PMAX:
                row["fold_status"] = "too_long"
            elif not (bits >= BITS):
                row["fold_status"] = "lowbits"
            else:
                row["fold_status"] = "fold"
            row["tier"] = ("A" if len(p) >= A_MIN else "B") if row["fold_status"] == "fold" else ""
            row["f16"] = int(row["fold_status"] == "fold" and len(p) >= F16)
            rows.append(row)
        if missing:
            warnings.append(f"[gates] WARNING {tag}: {len(missing)} loci have no selector row: {missing[:5]}")

    # ---- promiscuous-parent count (loci sharing the FINAL parent gene, per scope)
    share = collections.Counter((r["scope"], r.get("final_gene", "")) for r in rows if r.get("final_gene"))
    for r in rows:
        r["n_loci_same_parent_gene"] = share.get((r["scope"], r.get("final_gene", "")), 0)

    # ---- sha1 dedupe -> fold representative + jobname (the jobname carries the peptide's sha1: ColabFold resumes on it)
    first = {}
    for r in sorted(rows, key=lambda r: (r["scope"], r["chrom"], ival(r.get("merged_start")), r["locus_id"])):
        if r["fold_status"] != "fold":
            r["jobname"], r["is_fold_rep"] = "", ""
            continue
        k = r["pep_sha1"]
        if k not in first:
            first[k] = jobname(r["rep_cand_id"], r["final_ensp"], r["peptide"])
            r["is_fold_rep"] = 1
        else:
            r["is_fold_rep"] = 0
        r["jobname"] = first[k]

    write_tsv(f"{res}/objects.tsv", rows, OBJECT_COLS, comment=f"cmd: python3 scripts/filter_peptides_for_folding.py gates --scope {scope}")
    write_tsv(f"{res}/gateS_blocked.tsv", blocked_log, BLOCKED_COLS)

    # ---- the fold manifest in the peptide_metrics schema (assign_structure_calls.py reads it): the Tier A objects (F15)
    rs = [r for r in rows if r.get("tier") == "A"]
    d = f"{res}/structure/pep"
    os.makedirs(d, exist_ok=True)
    pm = [dict(label=r["locus_id"], cand_id=r["rep_cand_id"], chrom=r["chrom"], start=r["merged_start"],
               end=r["merged_end"], strand=r["strand"], parent_ensp=r["final_ensp"], gw_status="ok",
               gw_bits=r["gw_bits"], pep_len=r["pep_len"], n_stop_X=r["n_stop_X"], pep_sha1=r["pep_sha1"],
               jobname=r["jobname"], in_locus_frac=r["in_locus_frac"], locus_covered_frac=r["locus_covered_frac"],
               coverage_correct="NA", ident_F_correct="NA", fold_status="fold", scope=r["scope"],
               tier=r["tier"], f16=r["f16"], object="W-SEL", final_gene=r["final_gene"], outcome=r["outcome"],
               is_fold_rep=r["is_fold_rep"], pred_start=r["pred_start"], pred_end=r["pred_end"],
               gw_strand=r["gw_strand"]) for r in rs]
    write_tsv(f"{d}/peptide_metrics.tsv", pm, PM_COLS)
    with open(f"{d}/peptides_fold.fa", "w") as fh:
        for r in rs:
            if r["is_fold_rep"] == 1:
                fh.write(f">{r['jobname']}\n{r['peptide']}\n")
    nfa = sum(1 for r in rs if r["is_fold_rep"] == 1)
    # the first `[gates] ` line is the summary filter_peptides_for_folding.sbatch copies into PROGRESS.md
    print(f"[gates] {len(rs)} loci pass -> {nfa} distinct peptides to fold -> {d}/peptides_fold.fa")
    for w in warnings:
        print(w)

    # ---- summary + STOP gate
    oc = collections.Counter(r["outcome"] for r in rows)
    fs = collections.Counter(r["fold_status"] for r in rows)
    nor = collections.Counter(r.get("no_object_reason", "") for r in rows if r["fold_status"] == "no_peptide")
    print(f"[gates] scope={scope}: {len(rows)} loci; selector outcome {dict(oc)}; fold_status {dict(fs)}; "
          f"no-object reasons {dict(nor)}")
    print(f"[gates] KRAB-ZNF final parents: {sum(r.get('krab_znf', 0) for r in rows)} loci "
          f"({sum(1 for r in rows if r.get('krab_znf') and r['outcome'] == 'changed')} as CHANGED winners); "
          f"window cap binds at {sum(r['cap_binds'] for r in rows)} loci; swaps blocked {len(blocked_log)} "
          f"(by {dict(collections.Counter(b['blocked_by'] for b in blocked_log))}); Gate P {'ON' if gate_p_on else 'OFF'}")
    stop = False
    stop_tiers = C.get("RESCUE_STOP_TIERS", "A B").split()     # STOP only on these tiers (S1: A); the others WARN
    for c in C.chromosomes():
        for tier in ("A", "B"):
            n = sum(1 for r in rows if r["scope"] == c and r.get("tier") == tier)
            fc = C.forecast(tier, c)
            flag = n > C.f("RESCUE_STOP_FACTOR") * fc
            if tier in stop_tiers:
                stop |= flag
            print(f"[gates] chr{c} Tier {tier}: {n} loci (forecast {fc}; ratio {n / fc:.2f})"
                  + (("  ** > 2x FORECAST -> STOP **" if tier in stop_tiers else "  ** > 2x forecast -> WARN (tier not in RESCUE_STOP_TIERS) **") if flag else ""))
        print(f"[gates] chr{c} F16 (pep>={F16} & bits>={BITS:g}) loci: "
              f"{sum(1 for r in rows if r['scope'] == c and r.get('f16') == 1)}")
    return 3 if stop else 0


# ====================================================================== cds-guard
def cds_bed_for(C, chroms):
    """The protein-coding exon mask at CDS level, from the scope GTF (built once per chromosome set; lane-level cache)."""
    tag = "_".join(chroms)
    cache = C.get("RESCUE_CDS_CACHE") or f"{C['RESCUE_RESULTS']}/ref"
    bed = f"{cache}/cds_protein_coding_chr{tag}.bed"
    if os.path.exists(bed):
        return bed
    os.makedirs(cache, exist_ok=True)
    want = {f"chr{c}" for c in chroms}
    rows = set()
    with open(C["GENCODE_V48_GTF"]) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.split("\t", 9)
            if f[0] not in want or f[2] != "CDS" or 'gene_type "protein_coding"' not in f[8]:
                continue
            i = f[8].find('gene_name "')
            g = f[8][i + 11:f[8].find('"', i + 11)] if i >= 0 else "NA"
            rows.add((f[0], int(f[3]) - 1, int(f[4]), g))
    tmp = bed + f".tmp{os.getpid()}"
    with open(tmp, "w") as o:
        for r in sorted(rows):
            o.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\n")
    os.replace(tmp, bed)
    return bed


_W = {}             # per worker: the proteome and the genome FASTA pattern (set by _init)


def _init(proteome_fa, genome_pattern):
    _W["prot"] = read_fasta(proteome_fa)
    _W["genome"] = genome_pattern


def _job(a):
    ensp, chrom, s, e = a
    return (ensp, chrom, s, e), tfasty_features(_W["prot"].get(ensp, ""), chrom, s, e, ensp, _W["genome"])


def od18_reason(r, maxid):
    if r["object_in_parent_gene"] != "1" and r["object_in_parent_gene"] != 1:
        return "not_parent_cds"
    parts = []
    if int(r["n_stops"] or 0) > 0:
        parts.append(f"stops={r['n_stops']}")
    if int(r["n_shifts"] or 0) > 0:
        parts.append(f"shifts={r['n_shifts']}")
    if r["ident_w"] == "" or float(r["ident_w"]) <= maxid:
        parts.append(f"ident_w={r['ident_w'] or 'NA'}<={maxid:g}")
    return "REMOVED(parent_cds & intact & ident_w>%g)" % maxid if not parts else "retained(parent_cds; " + ", ".join(parts) + ")"


def cds_guard(C, scope):
    RES = C["RESCUE_RESULTS"]
    MAXID = float(C.get("RESCUE_OD18_MAX_IDENT", "0.90"))
    cds = Bed(cds_bed_for(C, C.chromosomes()))
    objs = {}
    f = f"{RES}/objects.tsv"
    if os.path.exists(f):
        objs.update({r["locus_id"]: r for r in read_tsv(f)})
    d = f"{RES}/structure/pep"
    pmf = f"{d}/peptide_metrics.tsv"
    src = pmf + ".before_cds_guard" if os.path.exists(pmf + ".before_cds_guard") else pmf     # idempotent: always from the pre-guard manifest
    work, rows = {}, []
    for m in read_tsv(src):
        s, e = int(m["pred_start"]), int(m["pred_end"])
        lid = m["label"].replace("CTRL_", "")
        gene = objs.get(lid, {}).get("final_gene", m.get("final_gene", ""))
        genes = cds.genes(m["chrom"], s, e)
        rows.append(dict(scope=scope, arm=ARM_COL, label=m["label"], locus_id=lid, cand_id=m["cand_id"], chrom=m["chrom"],
                         footprint=f"{m['chrom']}:{s}-{e}", parent_gene=gene, parent_ensp=m["parent_ensp"], pep_len=m["pep_len"],
                         jobname=m["jobname"], object_in_parent_gene=int(gene.upper() in {g.upper() for g in genes}),
                         cds_overlap_object=int(bool(genes)), cds_genes=";".join(sorted(genes))))
        work[(m["parent_ensp"], m["chrom"], s, e)] = None
    if work:
        with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", "4")), initializer=_init,
                  initargs=(C["PROTEOME_FA"], C["GENOME_CHR_FA_PATTERN"])) as p:
            for k, v in p.map(_job, list(work), chunksize=4):
                work[k] = v
    for r in rows:
        s, e = map(int, r["footprint"].split(":")[1].split("-"))
        r.update(work[(r["parent_ensp"], r["chrom"], s, e)])
        r["od18_removed"] = od18_rule(r["object_in_parent_gene"], r["n_stops"], r["n_shifts"], r["ident_w"], MAXID)
        r["od18_reason"] = od18_reason(r, MAXID)
    write_tsv(f"{RES}/cds_guard.tsv", rows, OD18_COLS,
              comment=f"OD-18 parent-CDS guard: pre-fold decisions PER LOCUS (filter_peptides_for_folding.py cds-guard --scope {scope}); "
                      f"rule: parent CDS & stops==0 & shifts==0 & ident_w>{MAXID:g}")
    removed = {r["label"] for r in rows if r["od18_removed"]}                                                   # PER LOCUS
    for fn in ("peptide_metrics.tsv", "peptides_fold.fa"):
        if not os.path.exists(f"{d}/{fn}.before_cds_guard"):
            shutil.copy2(f"{d}/{fn}", f"{d}/{fn}.before_cds_guard")
    pm_all = read_tsv(f"{d}/peptide_metrics.tsv.before_cds_guard")
    pm = [m for m in pm_all if m["label"] not in removed]
    keep_jobs = {m["jobname"] for m in pm}
    cols = list(pm_all[0].keys()) if pm_all else PM_COLS
    write_tsv(f"{d}/peptide_metrics.tsv", pm, cols)                                                           # always rewritten
    fa = read_fasta(f"{d}/peptides_fold.fa.before_cds_guard")
    with open(f"{d}/peptides_fold.fa", "w") as o:
        for k, v in fa.items():
            if k in keep_jobs:
                o.write(f">{k}\n{v}\n")
    n_rem = sum(1 for r in rows if r["od18_removed"])
    shared_kept = sorted({r["jobname"] for r in rows if r["od18_removed"] and r["jobname"] in keep_jobs})
    # the first `[cds-guard] ` line is the summary filter_peptides_for_folding.sbatch copies into PROGRESS.md
    print(f"[cds-guard] {len(rows)} objects, removed {n_rem} -> {len(pm)} kept; "
          f"retained parent-CDS {sum(1 for r in rows if str(r['object_in_parent_gene']) == '1' and not r['od18_removed'])}; "
          f"fold fasta {len(fa)} -> {sum(1 for k in fa if k in keep_jobs)} peptides"
          + (f"; shared peptides kept (another locus survives): {len(shared_kept)} {shared_kept}" if shared_kept else ""))
    for r in rows:
        if r["od18_removed"]:
            print(f"[cds-guard]   removed {r['label']} {r['parent_gene']} ident_w {r['ident_w']} stops {r['n_stops']} shifts {r['n_shifts']} jobname {r['jobname']}")
    return 0


# ====================================================================== CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description="Object evaluation of the rescue chain: evaluate (Gate S, Gate P, the object per locus, "
                                             "the pre-fold filter F15, the fold tiers) and cds-guard (the OD-18 parent-CDS guard).",
                                 epilog="filter_peptides_for_folding.sbatch copies the first '[gates] ' and '[cds-guard] ' lines of the tee'd logs "
                                        "into PROGRESS.md; evaluate exits 3 on the STOP gate.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("gates", "cds-guard"):
        sp = sub.add_parser(name)
        sp.add_argument("--scope", default="run", choices=["run"], help="the production scope (default run; the only scope shipped)")
    a = ap.parse_args(argv)
    C = config.load()
    return evaluate(C, a.scope) if a.cmd == "gates" else cds_guard(C, a.scope)


if __name__ == "__main__":
    sys.exit(main())
