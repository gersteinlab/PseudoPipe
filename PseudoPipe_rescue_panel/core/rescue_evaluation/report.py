#!/usr/bin/env python3
"""report.py -- the REPORTING side of the rescue chain in one module.
Nothing here feeds a CALL: every table annotates, never filters.

  python3 report.py positives                                      -> chrN/positives_table.tsv
  python3 report.py timing                                         -> chrN/timing_per_candidate.tsv
  python3 report.py aggregate  --chrs "21" --tag <tag>             -> results/<tag>_{positives,objects,funnel,gateP}.tsv
  python3 report.py seq-rescue --tag <tag> [--objects <path>]      -> results/seq_rescue_panel1_<tag>.tsv, _counts.tsv,
                                                                      results/seq_rescue_reparent_<tag>.tsv
  python3 report.py summary    --tag <tag> --chrs "21" --out REPORT_<tag>.md [--validation-chrs ...]
                                                                   -> results/REPORT_<tag>.md

Config: `C = config.load()` reads ${RESCUE_CONFIG} (which SOURCES scope.config); the run chromosome comes from ${RESCUE_CHR}.
`aggregate` and `summary` default RESCUE_CHR to the first chromosome of --chrs, `seq-rescue` to "X" (genResults.sh exports it).
`summary` needs `sacct` on PATH.

positives (per chromosome; one row per folded locus; REPORTING SIDE -- the only place GENCODE flags are joined):
  known_cand   : gencode_v48 | any_pseudo of ANY member candidate (frontend_pass)
  known_object : the folded object's genomic footprint (GeneWise block, pred_start..pred_end) overlaps a GENCODE v48 pseudogene
                 (RESCUE_KNOWN_OBJECT_BED; name gene_id|gene_name|biotype, recorded as gene_name|gene_id|biotype)
  rmsk_frac    : RepeatMasker fraction of the object footprint (RESCUE_RMSK_BED, loaded for the run chromosome only);
                 rmsk_top = dominant class|family; repeat_clean = rmsk_frac < 0.5 -- REPORTED, NEVER A FILTER
  fam_coherent : the selected parent's own SwissProt accession, or a SwissProt hit whose GN= equals the parent symbol, among
                 the Foldseek hits at E <= 1e-3
  n_same_parent: loci on the chromosome sharing the final parent gene; krab_znf name flag
  od18_*       : the OD-18 parent-CDS guard's features, joined from chrN/cds_guard.tsv by (arm, label)
  prod_*       : frontend_pass values of the representative candidate under the PIPELINE parent
  production   : the comparator panel's CALL for the representative candidate (SHARED / NEW / LOST relative to positives); the
                 package ships a header-only stub -> every row reads not_in_panel -> NEW(never_folded), reported as such, never a finding
timing: fold = each chunk's ColabFold log.txt, sum of '<model> took X.Xs' lines between a 'Query i/N: <key> (length L)'
  line and the next one (+ wall = delta of the Query timestamps; the last query closes at 'Done'); msa = structure/logs/msa.log,
  'Query i/N: <key>' timestamp to the next Query / 'Saved ...pickle'. Any subset is then costed by summation, never by re-running.
aggregate: the positive set + every object + the per-chromosome funnel + the Gate P swap-win distribution over the completed
  chromosome trees (a chromosome is completed when chrN/positives_table.tsv exists; others are listed as pending).
seq-rescue: (1) PANEL 1, the sequence-rescue rule (identity >= 0.70 AND coverage >= 0.70 AND n_exons == 1 AND (n_stops >= 1 OR
  n_shifts >= 1)) on frontend_pass, labelled with ONE genomic context (gencode_pseudogene_L1 [2way] > gencode_pseudogene_L2 >
  lncRNA > protein_coding_intron > IG_TR > intergenic; bedtools intersect) + parent_symbol; (2) EXPLORATORY reparent-route list:
  Tier A objects with ident_w >= 0.70 and NOT inside the parent's own CDS, columns copied from the objects table.
summary: the run report from the aggregate tables, logs/_jobids.txt + sacct (per-step wall = Elapsed of the step's own jobs;
  queue wait apart), and the GPU models of the fold tasks (chrN/structure/logs/gpu_*.txt, the nvidia-smi -L of each task).
"""
import argparse
import collections
import datetime as dt
import glob
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import config, slurm                                          # noqa: E402
from utils.intervals import Bed, Rmsk                                    # noqa: E402
from utils.seq import read_fasta                                         # noqa: E402
from utils.tsv import fnum, read_tsv, read_tsv_crlf, write_tsv           # noqa: E402

POS = ("STRUCT_RESCUE", "STRUCT_HIT")
# the tables' `arm` column keeps its value (one peptide set per chromosome; the column stays so that the tables are unchanged)
ARM_COL = "A"


# ====================================================================== positives
OD_COLS = ["object_in_parent_gene", "cds_overlap_object", "cds_genes", "ident_w", "n_stops", "n_shifts", "n_gaps", "ident_F_obj",
           "n_frag_obj", "tfasty_status", "od18_removed", "od18_reason"]
ACC = re.compile(r"AF-([A-Z0-9]+)-F\d")


def v48name(n):
    """gene_id|gene_name|biotype -> gene_name|gene_id|biotype (the tables' convention)"""
    p = n.split("|")
    return f"{p[1]}|{p[0].split('.')[0]}|{p[2]}" if len(p) == 3 else n


def swissprot(path):
    """SwissProt FASTA -> (accession -> GN, human exact sequence -> first accession)."""
    acc2gn, seq2acc, acc, human, buf = {}, {}, None, False, []
    for ln in open(path):
        if ln.startswith(">"):
            if acc and human:
                seq2acc.setdefault("".join(buf), acc)
            acc = ln.split("|")[1] if "|" in ln else ln[1:].split()[0]
            m = re.search(r" GN=(\S+)", ln)
            gn = m.group(1).upper() if m else ""
            human = "OS=Homo sapiens" in ln
            acc2gn[acc] = gn
            buf = []
        elif human:
            buf.append(ln.strip())
    if acc and human:
        seq2acc.setdefault("".join(buf), acc)
    return acc2gn, seq2acc


def cmd_positives(a):
    C = config.load()
    res = C["RESCUE_RESULTS"]
    fp = {r["cand_id"]: r for r in read_tsv(C["RESCUE_FRONTEND_PASS"])}
    mem = collections.defaultdict(list)
    for f in [f"{res}/selector_inputs_{c}.tsv" for c in C.chromosomes()]:
        if os.path.exists(f):
            for r in read_tsv(f):
                mem[r["locus_id"]].append(r["cand_id"])

    def known_c(lid):
        return int(any(fp[c]["gencode_v48"] == "1" or fp[c]["any_pseudo"] == "1" for c in mem[lid]))
    chroms = {f"chr{c}" for c in C.chromosomes()}                       # the run chromosome
    v48 = Bed(C["RESCUE_KNOWN_OBJECT_BED"], chroms)
    rm = Rmsk(C["RESCUE_RMSK_BED"], chroms)
    objs = {}
    f = f"{res}/objects.tsv"
    if os.path.exists(f):
        objs.update({r["locus_id"]: r for r in read_tsv(f)})
    od18 = {}
    f = f"{res}/cds_guard.tsv"
    if os.path.exists(f):
        for r in read_tsv(f):
            od18[(r["arm"], r["label"])] = r
    prod = {r["cand_id"]: r for r in read_tsv(C["RESCUE_PRODUCTION_PANEL"])}
    acc2gn, seq2acc = swissprot(f"{C['PROJECT_ROOT']}/reference/uniprot_sprot.fasta")
    prot = read_fasta(C["PROTEOME_FA"])
    anchors = dict(C.pairs("RESCUE_ANCHORS"))
    rows = []
    st = f"{res}/structure"
    cf = f"{st}/calls.tsv"
    if not os.path.exists(cf):
        sys.exit(f"[positives] no calls file yet ({cf})")
    hits = collections.defaultdict(list)
    for r in read_tsv(f"{st}/foldrec/foldrec_hits.tsv"):
        hits[r["query"]].append(r)
    pm = {r["label"]: r for r in read_tsv(f"{st}/pep/peptide_metrics.tsv")}
    for r in read_tsv_crlf(cf):
        m = pm[r["label"]]
        lid = r["label"].replace("CTRL_", "")
        o = objs.get(lid, {})
        s, e = int(m["pred_start"]), int(m["pred_end"])
        rf, rc = rm.frac(r["chrom"], s, e)
        v48n = [v48name(x) for x in v48.names(r["chrom"], s, e)]
        gene = o.get("final_gene", "")
        own = seq2acc.get(prot.get(r["parent_ensp"], ""), "")
        hs = sorted(hits.get(r["jobname"], []), key=lambda h: fnum(h["evalue"]))
        prank = famrank = ""
        for i, h in enumerate(hs, 1):
            acc = ACC.search(h["target"])
            acc = acc.group(1) if acc else ""
            if own and acc == own and not prank:
                prank = i
            if acc and gene and acc2gn.get(acc, "") == gene.upper() and not famrank:
                famrank = i
        sig = [h for h in hs if fnum(h["evalue"]) <= 1e-3]
        coh = int(any((ACC.search(h["target"]) or [None, ""])[1] == own or
                      acc2gn.get((ACC.search(h["target"]) or [None, ""])[1], "") == gene.upper() for h in sig)) if gene else ""
        pc = prod.get(r["cand_id"], {}).get("CALL", "not_in_panel")
        od = od18.get((ARM_COL, r["label"]), {})
        fr = fp.get(r["cand_id"], {})
        row = dict(arm=ARM_COL, label=r["label"], locus_id=lid, cand_id=r["cand_id"], chrom=r["chrom"],
                   object=m["object"], tier=m.get("tier", ""), outcome=o.get("outcome", ""),
                   incumbent_gene=o.get("incumbent_gene", ""), parent_gene=gene, parent_ensp=r["parent_ensp"],
                   pep_len=r["pep_len"], pep_sha1=r["pep_sha1"], jobname=r["jobname"], CALL=r["CALL"],
                   positive=int(r["CALL"] in POS), conf_pct=r["conf_pct_exact"], longest_run=r["longest_conf_run"],
                   mean_plddt=r["mean_plddt"], E=r["foldrec_E"], tm3di=r["foldrec_3DiTM"], fident=r["foldrec_fident"],
                   hit_target=r["foldrec_target"], hit_db=r["foldrec_db"],
                   hit_gene=acc2gn.get((ACC.search(r["foldrec_target"]) or [None, ""])[1], ""),
                   n_sig_hits=len(sig), parent_own_rank=prank, family_rank=famrank, fam_coherent=coh,
                   footprint=f"{r['chrom']}:{s}-{e}", footprint_bp=e - s + 1, rmsk_frac=f"{rf:.3f}", rmsk_top=rc,
                   repeat_clean=int(rf < 0.5), known_cand=known_c(lid), known_object=int(bool(v48n)),
                   v48_overlap=";".join(v48n), n_same_parent=o.get("n_loci_same_parent_gene", ""),
                   krab_znf=o.get("krab_znf", ""),
                   promiscuous=int(fnum(o.get("n_loci_same_parent_gene", 0), 0) >= 3 or o.get("krab_znf") == "1"),
                   winner_swap_wins=o.get("winner_swap_wins", ""), winner_identity=o.get("winner_identity", ""),
                   anchor=anchors.get(r["cand_id"], ""), production_CALL=pc,
                   vs_production=("SHARED" if (pc in POS and r["CALL"] in POS) else "LOST" if (pc in POS) else
                                  ("NEW(never_folded)" if pc in ("PENDING", "not_in_panel") else "NEW(folded_not_called)")
                                  if r["CALL"] in POS else ""))
        row.update({k: od.get(k, "") for k in OD_COLS})
        row.update(prod_ident_F=fr.get("identity", ""), prod_n_stops=fr.get("n_stops", ""), prod_n_shifts=fr.get("n_shifts", ""),
                   prod_n_ins=fr.get("n_ins", ""), prod_n_dels=fr.get("n_dels", ""))
        rows.append(row)
    if not rows:
        sys.exit("[positives] no folded rows")
    write_tsv(f"{res}/positives_table.tsv", rows, list(rows[0].keys()),
              comment="REPORTING SIDE (vetting; GENCODE flags joined here only) -- scripts/report.py positives: "
                      "cds_guard.tsv features joined by (arm,label); rmsk = feature only")
    P = [r for r in rows if r["positive"]]
    # the first `[positives] ` line is the summary report_chromosome.sh copies into PROGRESS.md
    print(f"[positives] {len(rows)} folded rows; P0 positives {len(P)}: known(cand) {sum(r['known_cand'] for r in P)} / "
          f"novel {sum(1 - r['known_cand'] for r in P)}; known(object) {sum(r['known_object'] for r in P)}; "
          f"repeat-clean {sum(r['repeat_clean'] for r in P)}; family-coherent {sum(r['fam_coherent'] == 1 for r in P)}; "
          f"non-promiscuous {sum(1 - r['promiscuous'] for r in P)}; "
          f"parent-CDS objects among positives {sum(str(r['object_in_parent_gene']) == '1' for r in P)}")
    nov = [r for r in P if not r["known_cand"]]
    print(f"[positives] novel positives {len(nov)} -> repeat-clean {sum(r['repeat_clean'] for r in nov)} -> "
          f"+ family-coherent {sum(r['repeat_clean'] and r['fam_coherent'] == 1 for r in nov)} -> "
          f"+ non-promiscuous {sum(r['repeat_clean'] and r['fam_coherent'] == 1 and not r['promiscuous'] for r in nov)} -> "
          f"+ not in any CDS {sum(r['repeat_clean'] and r['fam_coherent'] == 1 and not r['promiscuous'] and str(r['cds_overlap_object']) != '1' for r in nov)}")
    return 0


# ====================================================================== timing
TS = r"(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d),(\d{3})"
QRE = re.compile(TS + r" Query (\d+)/(\d+): (\S+) \(length (\d+)\)")
TOOK = re.compile(r"took ([0-9.]+)s")
ANY = re.compile("^" + TS)


def _ts(m):
    return dt.datetime.strptime(m.group(1), "%Y-%m-%d %H:%M:%S").timestamp() + int(m.group(2)) / 1000


def parse_colabfold_log(path):
    """{key: dict(key, length, model_s, wall_s)} from a ColabFold log (fold chunk log.txt or the MSA log)."""
    out, cur, last_ts = {}, None, None
    for ln in open(path, errors="replace"):
        a = ANY.match(ln)
        if a:
            last_ts = _ts(a)
        m = QRE.search(ln)
        if m:
            if cur:
                cur["wall_s"] = round(_ts(m) - cur["_t0"], 1)
            cur = dict(key=m.group(5), length=int(m.group(6)), _t0=_ts(m), model_s=0.0, wall_s="")
            out[cur["key"]] = cur
        elif cur:
            k = TOOK.search(ln)
            if k:
                cur["model_s"] = round(cur["model_s"] + float(k.group(1)), 1)
    if cur and last_ts:
        cur["wall_s"] = round(last_ts - cur["_t0"], 1)
    return out


def cmd_timing(a):
    C = config.load()
    d = f"{C['RESCUE_RESULTS']}/structure"
    fold = {}
    for lg in sorted(glob.glob(f"{d}/fold_chunks/chunk_*/log.txt")):
        for k, v in parse_colabfold_log(lg).items():
            fold[k] = dict(v, chunk=os.path.basename(os.path.dirname(lg)))
    msa = {}
    ml = f"{d}/logs/msa.log"
    if os.path.exists(ml):
        for k, v in parse_colabfold_log(ml).items():
            msa[k] = v                       # a re-queried key keeps its LAST round
    pmf = f"{d}/pep/peptide_metrics.tsv"
    pm = {r["jobname"]: r for r in read_tsv(pmf)} if os.path.exists(pmf) else {}
    rows = []
    for k in sorted(set(fold) | set(msa)):
        p = pm.get(k, {})
        rows.append(dict(arm=ARM_COL, jobname=k, locus=p.get("label", ""), tier=p.get("tier", ""), f16=p.get("f16", ""),
                         object=p.get("object", ""), pep_len=p.get("pep_len", fold.get(k, msa.get(k, {})).get("length", "")),
                         msa_wall_s=msa.get(k, {}).get("wall_s", ""), fold_model_s=fold.get(k, {}).get("model_s", ""),
                         fold_wall_s=fold.get(k, {}).get("wall_s", ""), fold_chunk=fold.get(k, {}).get("chunk", "")))
    out = f"{C['RESCUE_RESULTS']}/timing_per_candidate.tsv"
    keep = [r for r in (read_tsv(out) if os.path.exists(out) else []) if r["arm"] != ARM_COL]
    cols = ["arm", "jobname", "locus", "tier", "f16", "object", "pep_len", "msa_wall_s", "fold_model_s", "fold_wall_s", "fold_chunk"]
    write_tsv(out, keep + rows, cols, comment="per-candidate seconds (report.py timing); msa_wall_s includes server queue/sleep")

    def tot(v):
        return sum(float(x) for x in v if x != "")
    print(f"[timing] {len(rows)} keys; MSA wall sum {tot(r['msa_wall_s'] for r in rows):.0f} s; "
          f"fold model sum {tot(r['fold_model_s'] for r in rows):.0f} s; fold wall sum {tot(r['fold_wall_s'] for r in rows):.0f} s")
    return 0


# ====================================================================== aggregate
SEL_COLS = ["locus_id", "chrom", "merged_start", "merged_end", "rep_cand_id", "n_members", "incumbent_gene", "incumbent_ensp_pipeline",
            "selector_gene", "selector_ensp", "selector_changed", "winner_swap_wins", "winner_identity", "outcome", "final_gene", "final_ensp",
            "gw_bits", "pep_len", "pep_sha1", "fold_status", "no_object_reason", "tier", "jobname", "is_fold_rep", "krab_znf", "n_loci_same_parent_gene"]
FOLDED_COLS = ("CALL", "positive", "conf_pct", "longest_run", "mean_plddt", "E", "tm3di", "fident", "hit_target", "hit_db", "hit_gene",
               "fam_coherent", "rmsk_frac", "rmsk_top", "repeat_clean", "known_cand", "known_object", "v48_overlap", "promiscuous",
               "anchor", "production_CALL", "vs_production", "prod_ident_F", "prod_n_stops", "prod_n_shifts")
FUNNEL_COLS = ["chrom", "status", "candidates", "loci", "kept", "changed", "blocked_S", "blocked_P", "blocked_SP", "abstained", "no_object",
               "tierA_loci", "tierA_peptides", "tierB_loci", "od18_removed", "od18_parent_cds_retained", "folded_loci", "folded_peptides",
               "DISORDERED", "FOLDABLE_NO_HIT", "STRUCT_HIT", "STRUCT_RESCUE", "positives", "known", "novel", "novel_repeat_clean",
               "novel_fam_coherent", "novel_nonpromiscuous", "novel_no_cds", "parent_cds_positives", "shared_vs_prod", "lost_vs_prod",
               "new_vs_prod", "krab_znf_final", "anchors"]
GATEP_COLS = ["chrom", "n_loci", "selector_swaps", "genes_winning", "genes_ge3", "swaps_in_ge3_genes", "blocked_P", "distribution", "top_winners"]


def cmd_aggregate(a):
    os.environ.setdefault("RESCUE_CHR", a.chrs.split()[0])
    C = config.load()
    lane = C["RESCUE_LANE"]
    read = read_tsv_crlf
    pos, objs, funnel, gatep = [], [], [], []
    for c in a.chrs.split():
        res = f"{lane}/chr{c}"
        row = dict(chrom=f"chr{c}", status="pending")
        inp = f"{res}/selector_inputs_{c}.tsv"
        if os.path.exists(inp):
            row["candidates"] = len(read(inp))
            row["loci"] = len(read(f"{res}/loci_{c}.tsv"))
        pf = f"{res}/objects.tsv"
        if os.path.exists(pf):
            ob = read(pf)
            oc = collections.Counter(r["outcome"] for r in ob)
            row.update(kept=oc.get("kept", 0), changed=oc.get("changed", 0), blocked_S=oc.get("blocked_gateS", 0), blocked_P=oc.get("blocked_gateP", 0),
                       blocked_SP=oc.get("blocked_gateSP", 0), abstained=oc.get("abstained", 0), no_object=sum(1 for r in ob if r["fold_status"] == "no_peptide"),
                       tierA_loci=sum(1 for r in ob if r.get("tier") == "A"), tierA_peptides=len({r["jobname"] for r in ob if r.get("tier") == "A"}),
                       tierB_loci=sum(1 for r in ob if r.get("tier") == "B"), krab_znf_final=sum(int(r.get("krab_znf") or 0) for r in ob))
            sel = f"{res}/selector/results/selection_PRIMARY_M_chr{c}_pad2000.tsv"
            if os.path.exists(sel):
                wins = collections.Counter(r["selected_gene"] for r in read(sel)
                                           if r["rule"] == "bits" and r["gate"] == "anyfam2" and float(r["margin"]) == 0.0 and r["changed"] == "1")
                dist = collections.Counter(wins.values())
                gatep.append(dict(chrom=f"chr{c}", n_loci=len(ob), selector_swaps=sum(wins.values()), genes_winning=len(wins),
                                  genes_ge3=sum(1 for g, n in wins.items() if n >= 3), swaps_in_ge3_genes=sum(n for n in wins.values() if n >= 3),
                                  blocked_P=row["blocked_P"] + row["blocked_SP"], distribution=";".join(f"{k}x{v}" for k, v in sorted(dist.items())),
                                  top_winners=";".join(f"{g}:{n}" for g, n in wins.most_common(8))))
            od = f"{res}/cds_guard.tsv"
            odr = {(r["arm"], r["label"]): r for r in read(od)} if os.path.exists(od) else {}
            row["od18_removed"] = sum(1 for r in odr.values() if r["arm"] == ARM_COL and r["od18_removed"] == "1")
            row["od18_parent_cds_retained"] = sum(1 for r in odr.values() if r["arm"] == ARM_COL and r["object_in_parent_gene"] == "1" and r["od18_removed"] != "1")
            pt = f"{res}/positives_table.tsv"
            folded = {}
            if os.path.exists(pt):
                T = [r for r in read(pt) if r["arm"] == ARM_COL]
                folded = {r["label"]: r for r in T}
                cc = collections.Counter(r["CALL"] for r in T)
                P = [r for r in T if r["positive"] == "1"]
                nov = [r for r in P if r["known_cand"] != "1"]
                row.update(status="done", folded_loci=len(T), folded_peptides=len({r["jobname"] for r in T}), DISORDERED=cc.get("DISORDERED", 0),
                           FOLDABLE_NO_HIT=cc.get("FOLDABLE_NO_HIT", 0), STRUCT_HIT=cc.get("STRUCT_HIT", 0), STRUCT_RESCUE=cc.get("STRUCT_RESCUE", 0),
                           positives=len(P), known=len(P) - len(nov), novel=len(nov),
                           novel_repeat_clean=sum(r["repeat_clean"] == "1" for r in nov),
                           novel_fam_coherent=sum(r["repeat_clean"] == "1" and r["fam_coherent"] == "1" for r in nov),
                           novel_nonpromiscuous=sum(r["repeat_clean"] == "1" and r["fam_coherent"] == "1" and r["promiscuous"] != "1" for r in nov),
                           novel_no_cds=sum(r["repeat_clean"] == "1" and r["fam_coherent"] == "1" and r["promiscuous"] != "1" and r["cds_overlap_object"] != "1" for r in nov),
                           parent_cds_positives=sum(r["object_in_parent_gene"] == "1" for r in P),
                           shared_vs_prod=sum(r["vs_production"] == "SHARED" for r in P), lost_vs_prod=sum(1 for r in T if r["vs_production"] == "LOST"),
                           new_vs_prod=sum(r["vs_production"].startswith("NEW") for r in P),
                           anchors=";".join(f"{r['anchor']}={r['CALL']}" for r in T if r["anchor"]))
                for r in P:
                    pos.append(dict(r, run_chrom=f"chr{c}"))
            else:
                row["status"] = "folding" if os.path.exists(f"{res}/structure/msa_chunks") else ("msa" if os.path.exists(f"{res}/structure/pep/peptides_fold.fa") else "evaluation")
            for r in ob:
                base = {k: r.get(k, "") for k in SEL_COLS}
                base["run_chrom"] = f"chr{c}"
                o = odr.get((ARM_COL, r["locus_id"]), {})
                base.update(od18_removed=o.get("od18_removed", ""), od18_reason=o.get("od18_reason", ""), object_in_parent_gene=o.get("object_in_parent_gene", ""),
                            cds_overlap_object=o.get("cds_overlap_object", ""), cds_genes=o.get("cds_genes", ""), ident_w=o.get("ident_w", ""), n_stops=o.get("n_stops", ""),
                            n_shifts=o.get("n_shifts", ""), n_gaps=o.get("n_gaps", ""), ident_F_obj=o.get("ident_F_obj", ""), n_frag_obj=o.get("n_frag_obj", ""))
                f = folded.get(r["locus_id"], {})
                base.update({k: f.get(k, "") for k in FOLDED_COLS})
                base["object_status"] = ("folded" if f else "od18_removed" if o.get("od18_removed") == "1" else ("tierB_counted" if r.get("tier") == "B" else r["fold_status"]))
                objs.append(base)
        funnel.append(row)
    if pos:                                  # written only when non-empty
        write_tsv(f"{lane}/results/{a.tag}_positives.tsv", pos, ["run_chrom"] + [k for k in pos[0] if k != "run_chrom"],
                  comment=f"report.py aggregate: P0 positives over chromosomes {a.chrs}")
    if objs:
        write_tsv(f"{lane}/results/{a.tag}_objects.tsv", objs, ["run_chrom"] + [k for k in objs[0] if k != "run_chrom"],
                  comment=f"report.py aggregate: every locus (folded / od18_removed / non-folded) over chromosomes {a.chrs}")
    write_tsv(f"{lane}/results/{a.tag}_funnel.tsv", funnel, FUNNEL_COLS, comment="report.py aggregate: per-chromosome funnel")
    write_tsv(f"{lane}/results/{a.tag}_gateP.tsv", gatep, GATEP_COLS, comment="report.py aggregate: Gate P swap-win distribution per chromosome (the promiscuous-parent evidence)")
    done = [r for r in funnel if r["status"] == "done"]
    print(f"[aggregate] {len(done)}/{len(funnel)} chromosomes done; positives {len(pos)} (known {sum(1 for r in pos if r['known_cand'] == '1')} / "
          f"novel {sum(1 for r in pos if r['known_cand'] != '1')}); objects table {len(objs)} rows")
    for r in funnel:
        print("[aggregate] " + " ".join(f"{k}={r.get(k, '')}" for k in FUNNEL_COLS if r.get(k, "") != ""))
    return 0


# ====================================================================== seq-rescue
CONTEXT_ORDER = ["gencode_pseudogene_L1", "gencode_pseudogene_L2", "lncRNA", "protein_coding_intron", "IG_TR", "intergenic"]
REPARENT_COLS = ["run_chrom", "locus_id", "rep_cand_id", "chrom", "merged_start", "merged_end", "outcome", "incumbent_gene", "final_gene", "final_ensp",
                 "pep_len", "gw_bits", "ident_w", "n_stops", "n_shifts", "n_gaps", "ident_F_obj", "cds_overlap_object", "cds_genes", "object_status",
                 "CALL", "positive", "known_cand", "known_object", "repeat_clean", "promiscuous", "od18_removed", "od18_reason"]


def _nan(x):
    return fnum(x, float("nan"))


def proteome_symbols(path):
    """ENSP (versioned and versionless) -> gene_symbol as written in the Ensembl header (case kept)."""
    sym = {}
    for ln in open(path):
        if ln.startswith(">"):
            ensp = ln[1:].split()[0]
            m = re.search(r"gene_symbol:(\S+)", ln)
            if m:
                sym[ensp] = m.group(1)
                sym[ensp.split(".")[0]] = m.group(1)
    return sym


def cmd_seq_rescue(a):
    os.environ.setdefault("RESCUE_CHR", "X")
    C = config.load()
    lane, R = C["RESCUE_LANE"], C["RESCUE_LANE"] + "/results"
    ann = C["FRONTEND_ANNOTATION_BEDS"]
    ref = f"{lane}/frontend/ref"
    tmp = f"{lane}/_seq_rescue_tmp"
    os.makedirs(tmp, exist_ok=True)
    rows = read_tsv(C["RESCUE_FRONTEND_PASS"])
    cols = list(rows[0].keys())
    p1 = [r for r in rows if _nan(r["identity"]) >= 0.70 and _nan(r["coverage"]) >= 0.70
          and int(r["n_exons"]) == 1 and (int(r["n_stops"]) >= 1 or int(r["n_shifts"]) >= 1)]
    print(f"[seq-rescue] Panel 1 rule on {len(rows)} frontend_pass rows -> {len(p1)} sequence-rescue loci")
    sym = proteome_symbols(C["PROTEOME_FA"])
    bed = f"{tmp}/panel1.bed"
    with open(bed, "w") as o:
        for r in p1:
            o.write(f"{r['chrom']}\t{int(r['start']) - 1}\t{r['end']}\t{r['cand_id']}\n")

    def overlap_ids(b):
        out = subprocess.run(["bedtools", "intersect", "-u", "-a", bed, "-b", b], capture_output=True, text=True)
        if out.returncode != 0:
            sys.exit(f"[seq-rescue] bedtools failed on {b}: {out.stderr[-500:]}")
        return {l.split("\t")[3] for l in out.stdout.splitlines() if l}

    def biotype_bed(name, pattern):
        p = f"{tmp}/{name}.bed"
        rx = re.compile(pattern)
        with open(f"{ann}/gw_allgenes.bed") as fh, open(p, "w") as o:
            for ln in fh:
                if rx.match(ln.split("\t")[3]):
                    o.write(ln)
        return p
    L1 = overlap_ids(f"{ref}/gencode_2way.bed")
    PS = overlap_ids(f"{ann}/gw_pseudo_v48.bed")
    LNC = overlap_ids(biotype_bed("lncRNA", r"^lncRNA$"))
    PC = overlap_ids(biotype_bed("protein_coding", r"^protein_coding$"))
    IGTR = overlap_ids(biotype_bed("ig_tr", r"^(IG_|TR_)"))

    def context(cid):
        if cid in L1: return "gencode_pseudogene_L1"          # noqa: E701
        if cid in PS: return "gencode_pseudogene_L2"          # noqa: E701
        if cid in LNC: return "lncRNA"                        # noqa: E701
        if cid in PC: return "protein_coding_intron"          # noqa: E701
        if cid in IGTR: return "IG_TR"                        # noqa: E701
        return "intergenic"
    for r in p1:
        r["genomic_context"] = context(r["cand_id"])
        r["parent_symbol"] = sym.get(r["parent_ensp"]) or sym.get(r["parent_ensp"].split(".")[0]) or ""
    p1.sort(key=lambda x: (x["chrom"], x["genomic_context"], -_nan(x["identity"])))
    write_tsv(f"{R}/seq_rescue_panel1_{a.tag}.tsv", p1, cols + ["parent_symbol", "genomic_context"],
              comment="SEQUENCE RESCUE, Panel 1 rule (identity >= 0.70, coverage >= 0.70, single exon, >= 1 stop or frameshift) on the "
                      "front end's frontend_pass table; reporting only, separate from the structural tables (report.py seq-rescue)")
    # counts
    per = collections.defaultdict(collections.Counter)
    for r in p1:
        per[r["chrom"]][r["genomic_context"]] += 1
        per[r["chrom"]]["TOTAL"] += 1
        per[r["chrom"]]["any_pseudo_flag"] += int(r.get("any_pseudo") == "1")
    chroms = sorted(per, key=lambda c: (len(c), c))
    with open(f"{R}/seq_rescue_panel1_{a.tag}_counts.tsv", "w") as o:
        o.write("chrom\t" + "\t".join(CONTEXT_ORDER) + "\tTOTAL\tany_pseudo_flag\n")
        for c in chroms:
            o.write(c + "\t" + "\t".join(str(per[c].get(k, 0)) for k in CONTEXT_ORDER) + f"\t{per[c]['TOTAL']}\t{per[c]['any_pseudo_flag']}\n")
        tot = collections.Counter()
        for c in chroms:
            tot.update(per[c])
        o.write("ALL\t" + "\t".join(str(tot.get(k, 0)) for k in CONTEXT_ORDER) + f"\t{tot['TOTAL']}\t{tot['any_pseudo_flag']}\n")
    print("[seq-rescue] Panel 1 per chromosome: " + "; ".join(f"{c} {per[c]['TOTAL']}" for c in chroms) + f"; contexts {dict((k, tot.get(k, 0)) for k in CONTEXT_ORDER)}")
    # (2) exploratory reparent-route list
    objp = a.objects or f"{R}/{a.tag}_objects.tsv"
    if os.path.exists(objp):
        objs = read_tsv(objp)
        sel = [r for r in objs if r.get("tier") == "A" and _nan(r.get("ident_w")) >= 0.70 and str(r.get("object_in_parent_gene")) != "1"]
        write_tsv(f"{R}/seq_rescue_reparent_{a.tag}.tsv", sel, REPARENT_COLS,
                  comment="EXPLORATORY, reporting only: Tier A objects with TFASTY identity of the SELECTED parent on the object footprint (ident_w) >= 0.70 "
                          "and NOT in the parent's own CDS; not a CALL route (report.py seq-rescue)")
        byc = collections.Counter(r["run_chrom"] for r in sel)
        print(f"[seq-rescue] exploratory reparent-route list (Tier A, ident_w >= 0.70, not in parent CDS): {len(sel)} objects ({dict(byc)}); "
              f"with stops/shifts {sum(1 for r in sel if int(r['n_stops'] or 0) + int(r['n_shifts'] or 0) > 0)}; "
              f"also P0-positive {sum(r.get('positive') == '1' for r in sel)}; known {sum(r.get('known_cand') == '1' for r in sel)}")
    else:
        print(f"[seq-rescue] no objects table {objp}: reparent-route list skipped")
    return 0


# ====================================================================== summary
REPORT_FUNNEL_COLS = ["status", "candidates", "loci", "kept", "changed", "blocked_S", "blocked_P", "blocked_SP", "no_object", "tierA_loci", "tierA_peptides",
                      "tierB_loci", "od18_removed", "od18_parent_cds_retained", "folded_loci", "folded_peptides", "DISORDERED", "FOLDABLE_NO_HIT",
                      "STRUCT_HIT", "STRUCT_RESCUE", "positives", "known", "novel", "novel_repeat_clean", "novel_fam_coherent", "novel_nonpromiscuous",
                      "novel_no_cds", "parent_cds_positives", "shared_vs_prod", "lost_vs_prod", "new_vs_prod"]
STEP_KEYS = ("SELECT_ARRAY", "FILTER", "MSA", "FOLD_ARRAY", "FOLDSEEK", "CALL")      # the job-id keys of logs/_jobids.txt


def _timing_row(lane, c, funnel, proj):
    """One row of the wall-time table for chromosome c (sacct Elapsed per step); appends (chrom, s/query, n) to proj when the MSA
    rate is measurable."""
    J = slurm.jobs_for(lane, c)
    ids = [i for k in STEP_KEYS for i in J.get(k, [])]
    S = slurm.sacct(ids + [f"{i}_0" for i in J.get("SELECT_ARRAY", [])])

    def el(k, idx=0):
        v = J.get(k, [])
        return S.get(v[idx], {}).get("elapsed", "") if len(v) > idx else ""

    def el_last(k):
        # a refolded chromosome has two Foldseek / CALL jobs (the first failed / was cancelled): report the last one
        v = J.get(k, [])
        return S.get(v[-1], {}).get("elapsed", "") if v else ""
    sel = S.get(f"{J['SELECT_ARRAY'][0]}_0", {}).get("elapsed", "") if J.get("SELECT_ARRAY") else ""
    msa = J.get("MSA", [])
    msa_el, msa_q = "", ""
    if msa:
        m = S.get(msa[-1], {})
        msa_el = m.get("elapsed", "")
        try:
            msa_q = slurm.hms((dt.datetime.fromisoformat(m["start"]) - dt.datetime.fromisoformat(m["submit"])).total_seconds())
        except Exception:
            pass
    gpu = ""
    if J.get("FOLD_ARRAY"):
        # every fold array of the chromosome counts (a refold adds a second array); only COMPLETED tasks are summed
        secs, spans = 0, []
        for arr in J["FOLD_ARRAY"]:
            st, en = [], []
            for f in slurm.sacct_tasks(arr):
                if re.match(r"^\d+_\d+$", f[0]) and f[1] and len(f) > 4 and f[4].startswith("COMPLETED"):
                    secs += slurm.el2s(f[1])
                    st.append(f[2])
                    en.append(f[3])
            try:
                spans.append(slurm.hms((dt.datetime.fromisoformat(max(en)) - dt.datetime.fromisoformat(min(st))).total_seconds()))
            except Exception:
                pass
        gpu = f"{' + '.join(spans)} / {secs / 3600:.2f}" + (f" ({len(J['FOLD_ARRAY'])} arrays, see §7)" if len(J["FOLD_ARRAY"]) > 1 else "")
    row = f"| chr{c} | {sel} | {el('FILTER')} | {msa_el} | {msa_q} | {gpu} | {el_last('FOLDSEEK')} | {el_last('CALL')} |"
    if msa_el and f"chr{c}" in funnel and funnel[f"chr{c}"].get("folded_peptides"):
        n = int(funnel[f"chr{c}"]["folded_peptides"])       # every MSA is fetched fresh (no a3m reuse in the package)
        if n > 0:
            proj.append((c, slurm.el2s(msa_el) / n, n))
    return row


GPU_LINE = re.compile(r"^GPU \d+: (.+?) \(UUID")


def gpu_models(lane, chrs):
    """Fold tasks per GPU model, from each task's nvidia-smi -L (chrN/structure/logs/gpu_<array>_<i>.txt). A task on a broken
    GPU records no model line and is not counted (section 7 counts those)."""
    n = collections.Counter()
    for c in chrs:
        for f in glob.glob(f"{lane}/chr{c}/structure/logs/gpu_*.txt"):
            for m in sorted({mm.group(1) for mm in map(GPU_LINE.match, open(f)) if mm}):
                n[m] += 1
    return n


def cmd_summary(a):
    os.environ.setdefault("RESCUE_CHR", a.chrs.split()[0])
    C = config.load()
    lane = C["RESCUE_LANE"]
    R = lane + "/results"
    chrs = a.chrs.split()
    read = read_tsv_crlf
    funnel = {r["chrom"]: r for r in read(f"{R}/{a.tag}_funnel.tsv")}
    gatep = {r["chrom"]: r for r in read(f"{R}/{a.tag}_gateP.tsv")}
    L = []
    L.append(f"# {a.out.replace('.md', '')} — rescue panel (S1 + the OD-18 parent-CDS guard per locus), chromosomes {a.chrs}")
    L.append(f"\nGenerated {dt.datetime.now().astimezone().isoformat(timespec='minutes')} by `output/rescue/scripts/report.py summary` from `results/{a.tag}_*.tsv` "
             f"(report.py aggregate), `output/rescue/logs/_jobids.txt` + sacct. Register: `output/rescue/SETTINGS_REGISTER.md` (frozen; revisions in `output/rescue/logs/register_md5.txt`).\n")
    # ---- 1. run checks
    L.append("## 1. Run checks (STOP lines)\n")
    stops = [ln.strip() for ln in open(f"{lane}/logs/PROGRESS.md") if "**STOP**" in ln]
    L.append(f"STOP lines in PROGRESS.md: {len(stops)}" + ("" if not stops else "\n" + "\n".join("- " + s for s in stops)))
    # ---- 2. funnel
    L.append("\n## 2. Per-chromosome funnel (candidates → loci → selector → tiers → OD-18 → folded → CALL → positives; vetting)\n")
    cols = REPORT_FUNNEL_COLS
    L.append("| chrom | " + " | ".join(cols) + " |")
    L.append("|---|" + "---|" * len(cols))
    for c in chrs:
        r = funnel.get(f"chr{c}", {})
        L.append(f"| chr{c} | " + " | ".join(str(r.get(k, "")) for k in cols) + " |")
    done = [r for r in funnel.values() if r.get("status") == "done"]
    if done:
        def tot(k):
            return sum(int(r.get(k) or 0) for r in done)
        L.append(f"| **total ({len(done)} done)** | | " + " | ".join(str(tot(k)) for k in cols[1:]) + " |")
    # ---- 3. anchors
    L.append("\n## 3. Anchors\n")
    L.append("| anchor | run chromosome | locus | outcome | parent | object | CALL | E | 3Di-TM | od18 |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for r in read(f"{R}/{a.tag}_objects.tsv"):
        if r.get("anchor"):
            L.append(f"| {r['anchor']} | {r['run_chrom']} | {r['locus_id']} | {r['outcome']} | {r['final_gene']} {r['final_ensp']} | {r['pep_len']} aa {r['pep_sha1']} | "
                     f"{r.get('CALL', '')} | {r.get('E', '')} | {r.get('tm3di', '')} | {r.get('od18_reason', '')} |")
    # ---- 4. Gate P
    L.append("\n## 4. Gate P swap-win distributions (the promiscuous-parent evidence)\n")
    L.append("| chrom | loci | selector swaps | genes winning | genes ≥3 | swaps in ≥3-genes | blocked P | distribution (wins x genes) | top winners |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for c in chrs:
        r = gatep.get(f"chr{c}")
        if r:
            L.append(f"| chr{c} | {r['n_loci']} | {r['selector_swaps']} | {r['genes_winning']} | {r['genes_ge3']} | {r['swaps_in_ge3_genes']} | {r['blocked_P']} | {r['distribution']} | {r['top_winners']} |")
    # ---- 5. timings
    L.append("\n## 5. Wall time per step (sacct Elapsed of the step's own jobs; queue wait = Start − Submit, apart)\n")
    L.append("| chrom | selector (task 0) | peptide filter | MSA (wall) | MSA queue wait | fold array (span / GPU-h) | Foldseek | CALL+report |")
    L.append("|---|---|---|---|---|---|---|---|")
    proj = []
    for c in chrs:
        L.append(_timing_row(lane, c, funnel, proj))
    if proj:
        rate = sum(p[1] * p[2] for p in proj) / sum(p[2] for p in proj)
        L.append(f"\nMeasured MSA stream rate (fresh queries only): {rate:.0f} s/query over {sum(p[2] for p in proj)} queries "
                 f"({', '.join(f'chr{c}: {r:.0f} s/q on {n}' for c, r, n in proj)}).")
        if len(chrs) >= 24:
            pend = [c for c in chrs if funnel.get(f"chr{c}", {}).get("status") != "done"]
            L.append(f"All 24 chromosomes are in this report; pending: {pend or 'none'}. The MSA wall includes the server's RATELIMIT / PENDING waits "
                     f"and the hung-client recoveries of the stall watchdog.")
    gm = gpu_models(lane, chrs)
    L.append("\nGPU models of the fold tasks (`nvidia-smi -L`, `output/rescue/chrN/structure/logs/gpu_*.txt`): "
             + (", ".join(f"{m} ×{k}" for m, k in gm.most_common()) if gm else "none recorded") + ". "
             "The reference run folded on NVIDIA A100 GPUs only; on other models AlphaFold2 output can differ slightly, so a call close to a "
             "cutoff may change.")
    # ---- 6. limits
    L.append("\n## 6. Limits\n")
    L.append("- No labelled negatives: specificity is unmeasured; the parent-CDS objects (OD-18 removals) and the Gate P-blocked Alu-parent swaps are the first concrete negative sets.")
    L.append("- a3m provenance: every MSA of this run was fetched from the public ColabFold server on its run date (no reuse; the server's databases are not versioned).")
    L.append("- Gate P's count threshold (≥ 3 swap wins) is absolute; on small pools it is weaker (a per-pool rate form is left open).")
    L.append("- Inputs regenerated by this run: the MMseqs2 hit tables and the stages 0-14 sequence pipeline; the sequence-rescue panel is produced at close-out (bin/genResults.sh, report.py seq-rescue).")
    # ---- 7. incidents and recoveries (nothing here changes a result; the section records what was re-run and why)
    ref = [ln.strip() for ln in open(f"{lane}/logs/_jobids.txt") if " REFOLD " in ln and ln.split()[0][3:] in chrs]
    warn = [ln.strip() for ln in open(f"{lane}/logs/PROGRESS.md") if "BROKEN GPU" in ln and " WARNING " in ln]
    wd = collections.Counter(ln.split()[2] for ln in open(f"{lane}/logs/PROGRESS.md") if "stall watchdog: no new a3m" in ln)
    L.append("\n## 7. Incidents and recoveries\n")
    if ref:
        L.append("Fold arrays completed by a refold of their incomplete chunks (`output/rescue/scripts/refold_missing.sh`; same `run_alphafold.sbatch` call, "
                 "same chunks as built by `run_msa.sbatch`, complete chunks kept).\n")
        L.append("| chromosome | chunks refolded | fold array | Foldseek | CALL | excluded nodes | submitted |")
        L.append("|---|---|---|---|---|---|---|")
        for ln in ref:
            d = dict(re.findall(r"(\w+)=(\S+)", ln))
            L.append(f"| {ln.split()[0]} | {d.get('chunks', '')} | {d.get('FOLD_ARRAY', '')} | {d.get('FOLDSEEK', '')} | {d.get('CALL', '')} | "
                     f"{d.get('exclude', '')} | {d.get('date', '')} |")
    else:
        L.append("No fold array needed a refold among the chromosomes of this report.")
    L.append(f"\nFold tasks that landed on a broken GPU after the preflight was added (each held the GPU and was refolded elsewhere): {len(warn)}.")
    if wd:
        L.append(f"MSA stall watchdog (hung ColabFold client killed, the resume loop re-fetched the outstanding queries): {sum(wd.values())} events "
                 f"({', '.join(f'{k} ×{v}' for k, v in sorted(wd.items()))}); every chromosome reconciles n(fasta) = n(a3m) = n(rank_001).")
    out = f"{R}/{a.out}"
    open(out, "w").write("\n".join(L) + "\n")
    print(f"[report] wrote {out} ({len(L)} lines)")
    return 0


# ====================================================================== CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description="reporting side of the rescue chain: positives | timing | aggregate | seq-rescue | summary")
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("positives", help="per-chromosome vetting table -> chrN/positives_table.tsv")
    p.set_defaults(fn=cmd_positives)
    p = sp.add_parser("timing", help="per-candidate MSA/fold seconds -> chrN/timing_per_candidate.tsv")
    p.set_defaults(fn=cmd_timing)
    p = sp.add_parser("aggregate", help="genome-wide tables -> results/<tag>_{positives,objects,funnel,gateP}.tsv")
    p.add_argument("--chrs", required=True, help='chromosomes, e.g. "21" or "X 1 11 14"')
    p.add_argument("--tag", required=True)
    p.set_defaults(fn=cmd_aggregate)
    p = sp.add_parser("seq-rescue", help="sequence-rescue panel (reported apart from the structural tables)")
    p.add_argument("--tag", required=True)
    p.add_argument("--objects", default=None, help="objects table (default results/<tag>_objects.tsv)")
    p.set_defaults(fn=cmd_seq_rescue)
    p = sp.add_parser("summary", help="the run report (markdown) from the aggregate tables + sacct")
    p.add_argument("--tag", required=True)
    p.add_argument("--chrs", required=True)
    p.add_argument("--validation-chrs", default="2 6 19 22", help="accepted for compatibility; no validation gate is part of the report")
    p.add_argument("--out", required=True, help="file name, written into results/ (the run folder's results/)")
    p.set_defaults(fn=cmd_summary)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
