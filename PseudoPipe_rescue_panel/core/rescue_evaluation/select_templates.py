#!/usr/bin/env python3
"""select_templates.py -- the reparent SELECTOR of the rescue chain, one module, six subcommands.

Every output table, column order, number format, 'NA'/'' convention, failure-row shape, note vocabulary and within-locus
row order is that of the version of record.  Annotation-free: the only inputs are the 16-column contract table
(RESCUE_INPUTS), the pipeline's own MMseqs2 hit tables, the TBLASTN hit BED and the proteome.

    candidates    MMseqs2 hits -> top-N candidate GENES per locus (+ the incumbent's gene, by fiat if unseeded)
    blast-source  add the TBLASTN raw-hit genes the MMseqs2 source missed (source=blast, gene_rank 1000+k)
    homology      ssearch36 of the INCUMBENT protein against every candidate protein at the locus (family gate input)
    genewise      GeneWise of every (locus, query protein) pair on ONE parent-independent window; peptides to .pep.fa
    select        one row per (locus, rule, gate, margin); PRIMARY = rule bits, gate anyfam2, margin 0
    cap-binding   the loci where the fixed-window cap binds (the window sits inside the locus)

Contract (checked at the start of main()):
    RESCUE_INPUTS        mandatory: the 16-column contract inputs tsv (chr<N>/selector_inputs_<N>.tsv)
    RESCUE_SELECTOR_OUT  optional: the selector's output root; default <RESCUE_RESULTS>/selector.  Tables land in <selector>/results/.
    RESCUE_CONFIG        the rescue folder's rescue.config (utils.config); RESCUE_CHR must be exported.
    WISECONFIGDIR        exported by the caller (GeneWise needs it); nothing is defaulted here.

ssearch36 runs with the deterministic statistics flags of utils.align (`-z 3`): sw_evalue / sw_bits of the homology table
therefore differ from the legacy clock-seeded shuffles (an intended change); sw_pident / sw_alnlen do not.

The chain (ext/rescue_chain_jobs/select_templates.sbatch) runs, per chromosome N, with every parameter read from the frozen
selector_config.json:
    candidates   --tier M --chroms N --flank 1000 --topn 15 --locus-span merged_blind --merge-gap 1000 --out <C0>
    blast-source --candidates <C0> --flank 1000 --topn-blast 15 --out <C1> [--blast-bed <RESCUE_BLAST_BED>]
    homology     --candidates <C1> --tag M_chrN_b1000 --workers W
    genewise     --candidates <C1> --window fixed --pad 2000 --max-window 35001 --timeout 900 --tag M_chrN_b1000_pad2000 --workers W
    select       --genewise <selector>/results/genewise_M_chrN_b1000_pad2000.tsv --tag PRIMARY_M_chrN_pad2000
                 --homology <selector>/results/homology_M_chrN_b1000.tsv --margins 0 --fam-evalue 0.001 --fam-override-ratio 2.0
    cap-binding  --candidates <C1> --pad 2000 --max-window 35001 --out <selector>/results/cap_binding_loci_M_chrN_b1000.txt
"""
import argparse
import collections
import math
import os
import shutil
import sys
import tempfile
import time
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import config                                                             # noqa: E402
from utils.align import map_to_genomic, overlap_bp, run_genewise_robust, ssearch36_m8, window_fixed   # noqa: E402
from utils.intervals import build_loci_index                                         # noqa: E402
from utils.seq import Proteome, bare, faidx_raw                                      # noqa: E402
from utils.tsv import read_tsv                                                       # noqa: E402

INPUTS_MSG = "[inputs] set RESCUE_INPUTS=<16-col contract inputs tsv>"
DEFAULT_WORKERS = int(os.environ.get("SLURM_CPUS_PER_TASK") or min(16, os.cpu_count() or 4))
DEFAULT_TMPDIR = os.environ.get("TMPDIR", "/tmp")


# =============================================================================== shared
def load_inputs(path):
    """(all rows, {locus_id: representative row}) of the contract table; the two leakage guards are re-asserted here."""
    rows = read_tsv(path)
    forbidden = [c for c in rows[0]
                 if c.lower() in ("pseudogene_name", "pseudogene_id", "pseudogene_biotype",
                                  "correct_parent_symbol", "correct_parent_ensp",
                                  "correct_parent_ensg", "truth_source", "parent_agrees")]
    if forbidden:
        raise SystemExit(f"[inputs] LEAKAGE GUARD: inputs carries truth columns {forbidden}")
    with open(path) as fh:
        if "ENSG" in fh.read():
            raise SystemExit("[inputs] LEAKAGE GUARD: inputs contains an ENSG string")
    reps = {r["locus_id"]: r for r in rows if r["locus_rep"] == "1"}
    return rows, reps


def stream_mmseqs_hits(path, loci_index, flank, progress_every=0):
    """Stream one chr<N>.mmseqs2.hits.tsv (headerless, 14 columns: 0 qseqid 1 chrom 2 pident 3 alnlen 4 mismatch 5 gapopen
    6 qstart 7 qend 8 sstart 9 send 10 evalue 11 bitscore 12 qlen 13 slen; sstart/send genomic, reversed on the minus strand)
    once against the flanked-loci index.  Returns {locus_id: {ensp: (best_bits, best_evalue, n_hits)}}."""
    out = collections.defaultdict(dict)
    n = 0
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            n += 1
            if progress_every and n % progress_every == 0:
                print(f"    ... {n:,} hit rows", flush=True)
            a, b = int(p[8]), int(p[9])
            if a > b:
                a, b = b, a
            hits = loci_index.which(p[1], a - 1, b)      # 1-based inclusive -> half-open [a-1, b)
            if not hits:
                continue
            ensp, bits, ev = p[0], float(p[11]), float(p[10])
            for lid in hits:
                d = out[lid]
                cur = d.get(ensp)
                if cur is None or bits > cur[0]:
                    d[ensp] = (bits, ev, (cur[2] + 1) if cur else 1)
                else:
                    d[ensp] = (cur[0], cur[1], cur[2] + 1)
    print(f"[candidates] streamed {n:,} MMseqs2 hit rows from {os.path.basename(path)}; "
          f"{len(out)} loci received >=1 hit (flank={flank})", flush=True)
    return out


def grow_blind(s0, e0, pool, gap):
    """The merged_blind locus span: absorb ANY candidate interval on the chromosome within `gap` bp, on coordinates alone."""
    grew = True
    while grew:
        grew = False
        for cs, ce in pool:
            if cs > e0 + gap or ce < s0 - gap:
                continue
            if cs < s0 or ce > e0:
                s0, e0 = min(s0, cs), max(e0, ce)
                grew = True
    return s0, e0


# =============================================================================== candidates
CAND_COLS = ["locus_id", "chrom", "start", "end", "locus_bp", "gene_rank", "gene_key",
             "mm_bits", "mm_evalue", "mm_nhits", "is_incumbent_gene", "added_by_fiat",
             "query_ensp", "query_role", "plen", "n_ensp_at_locus", "n_genes_at_locus",
             "source"]


def cmd_candidates(a, C, SEL):
    print("[candidates] loading proteome ...", flush=True)
    pro = Proteome(C["PROTEOME_FA"])
    print(f"[candidates] proteome: {len(pro.seq):,} proteins, {len(pro.gene_isoforms):,} genes")

    scope = tuple(C.scope_chromosomes())
    chroms = [bare(c) for c in (a.chroms if a.chroms is not None else " ".join(scope)).split()]
    for c in chroms:
        if c not in scope:
            sys.exit(f"[candidates] chromosome {c} is not in scope.config ({' '.join(scope)})")

    rows, reps = load_inputs(os.environ["RESCUE_INPUTS"])
    # annotation-free pool: every candidate interval on the chromosome, unkeyed
    allcand = collections.defaultdict(list)
    for r in rows:
        allcand[r["chrom"]].append((int(r["start"]), int(r["end"])))
    for c in allcand:
        allcand[c].sort()
    loci = []
    n_grown = 0
    for lid, r in reps.items():
        if not (a.tier == "all" or r["tier"] == a.tier):
            continue
        if bare(r["chrom"]) not in chroms:
            continue
        s0, e0 = int(r["start"]), int(r["end"])
        if a.locus_span == "merged_blind":
            s0, e0 = grow_blind(s0, e0, allcand[r["chrom"]], a.merge_gap)
            n_grown += (s0, e0) != (int(r["start"]), int(r["end"]))
        loci.append((lid, r["chrom"], s0, e0))
    loci.sort()
    print(f"[candidates] tier={a.tier} chroms={' '.join(chroms)}: {len(loci)} loci  (flank={a.flank}, "
          f"topN={a.topn}, locus_span={a.locus_span}"
          + (f", merge_gap={a.merge_gap}, grown={n_grown}" if a.locus_span == "merged_blind" else "")
          + ")")
    if not loci:
        sys.exit("[candidates] no loci selected")

    ix = build_loci_index(loci, a.flank)
    hits = {}
    for c in chroms:                              # one pass per chromosome that carries a locus; the index is chromosome-keyed
        if not any(bare(x[1]) == c for x in loci):
            continue
        hits.update(stream_mmseqs_hits(C.mmseqs_hits(c), ix, a.flank, progress_every=1000000))

    out = a.out or f"{SEL}/results/candidates_tier{a.tier}_flank{a.flank}_n{a.topn}.tsv"
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    n_written = n_nohit = 0
    shape = []
    with open(out, "w") as o:
        o.write("\t".join(CAND_COLS) + "\n")
        for lid, chrom, s, e in loci:
            inc = reps[lid]["pipeline_parent_ensp"]
            inc_r = pro.resolve(inc) or inc
            inc_gene = pro.gene_key(inc_r)
            d = hits.get(lid, {})
            if not d:
                n_nohit += 1
            # ENSP -> gene, keep the best-scoring ENSP and the best bits per gene
            gbest = {}
            for ensp, (bits, ev, nh) in d.items():
                g = pro.gene_key(ensp)
                if not g:
                    continue
                cur = gbest.get(g)
                if cur is None or bits > cur[0]:
                    gbest[g] = (bits, ev, ensp, (cur[3] + nh) if cur else nh)
                else:
                    gbest[g] = (cur[0], cur[1], cur[2], cur[3] + nh)
            ranked = sorted(gbest.items(), key=lambda kv: (-kv[1][0], kv[0]))
            keep = ranked[:a.topn]
            fiat = False
            if inc_gene and inc_gene not in dict(keep):
                keep.append((inc_gene, gbest.get(inc_gene, (float("nan"), float("nan"), "", 0))))
                fiat = inc_gene not in gbest
            shape.append((len(d), len(gbest),
                          next((i + 1 for i, (g, _) in enumerate(ranked) if g == inc_gene), None)))
            for rk, (g, (bits, ev, besthit, nh)) in enumerate(keep, 1):
                is_inc = int(g == inc_gene)
                queries = []                      # longest isoform, best MMseqs2 hit, and the incumbent ENSP for its own gene
                lg = pro.longest.get(g)
                if lg:
                    queries.append((lg, "longest"))
                if besthit and pro.resolve(besthit):
                    queries.append((pro.resolve(besthit), "besthit"))
                if is_inc:
                    queries.append((inc_r, "incumbent"))
                seen = set()
                for ensp, role in queries:
                    if ensp in seen:
                        continue
                    seen.add(ensp)
                    o.write("\t".join(str(x) for x in [
                        lid, chrom, s, e, e - s + 1,
                        (rk if rk <= a.topn else -1), g,
                        (f"{bits:.1f}" if bits == bits else "NA"),
                        (f"{ev:.3g}" if ev == ev else "NA"), nh,
                        is_inc, int(is_inc and fiat), ensp, role,
                        len(pro.seq.get(ensp, "")), len(d), len(gbest),
                        "mmseqs2"]) + "\n")
                    n_written += 1
    n_ensp = [x[0] for x in shape]
    n_gene = [x[1] for x in shape]
    incrank = [x[2] for x in shape if x[2]]
    med = lambda v: sorted(v)[len(v) // 2] if v else 0                   # noqa: E731
    print(f"[candidates] wrote {n_written:,} (locus, query-protein) rows -> {out}")
    print(f"[candidates] loci with zero MMseqs2 hits in the flanked window: {n_nohit}")
    print(f"[candidates] ENSPs overlapping a locus:  median {med(n_ensp)}  max {max(n_ensp)}")
    print(f"[candidates] genes after collapse:       median {med(n_gene)}  max {max(n_gene)}")
    print(f"[candidates] incumbent GENE's MMseqs2 bitscore rank: median {med(incrank)}, "
          f"rank 1 for {sum(1 for r in incrank if r == 1)}/{len(incrank)} loci, "
          f"absent from the hit set for {len(shape) - len(incrank)}")


# =============================================================================== blast-source
def stream_blast(loci_index, chrom_filter, path, progress_every=4000000):
    """One pass over the TBLASTN hit BED (chrom start end ENSP evalue pident:... name score).
    Returns {locus_id: {ensp: (best_score, best_E)}}; chrom_filter is a set of bare chromosome names."""
    out = collections.defaultdict(dict)
    n = 0
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            n += 1
            if progress_every and n % progress_every == 0:
                print(f"    ... {n:,} BLAST rows", flush=True)
            c = p[0][3:] if p[0].startswith("chr") else p[0]
            if chrom_filter and c not in chrom_filter:
                continue
            a, b = int(p[1]), int(p[2])
            if a > b:
                a, b = b, a
            for lid in loci_index.which(c, a, b):
                try:
                    sc = float(p[7])
                    e = float(p[4])
                except ValueError:
                    continue
                cur = out[lid].get(p[3])
                if cur is None or sc > cur[0]:
                    out[lid][p[3]] = (sc, e)
    print(f"[blast-source] streamed {n:,} BLAST rows; {len(out)} loci received >=1 hit", flush=True)
    return out


def cmd_blast_source(a, C, SEL):
    bed = a.blast_bed or C.get("RESCUE_BLAST_BED", "")
    if not bed:
        sys.exit("[blast-source] no TBLASTN hit BED: pass --blast-bed or set RESCUE_BLAST_BED in rescue.config")
    pro = Proteome(C["PROTEOME_FA"])
    base = read_tsv(a.candidates)
    cols = list(base[0].keys())
    by = collections.defaultdict(list)
    for r in base:
        by[r["locus_id"]].append(r)
    loci = [(lid, v[0]["chrom"], int(v[0]["start"]), int(v[0]["end"])) for lid, v in by.items()]
    loci.sort()
    chroms = {bare(x[1]) for x in loci}
    print(f"[blast-source] {len(loci)} loci from {os.path.basename(a.candidates)} on chromosomes "
          f"{' '.join(sorted(chroms))}; adding up to {a.topn_blast} BLAST-only genes each "
          f"(flank={a.flank})")

    ix = build_loci_index(loci, a.flank)
    bl = stream_blast(ix, chroms, bed)

    n_add = 0
    n_loci_add = 0
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as o:
        o.write("\t".join(cols) + "\n")
        for lid, chrom, s, e in loci:
            have = {r["gene_key"] for r in by[lid]}
            for r in by[lid]:
                o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
            gbest = {}
            for ensp, (sc, ev) in bl.get(lid, {}).items():
                ensp_r = pro.resolve(ensp)
                if not ensp_r:
                    continue                       # retired accession -- dropped, not guessed
                g = pro.gene_key(ensp_r)
                if not g or g in have:
                    continue
                cur = gbest.get(g)
                if cur is None or sc > cur[0]:
                    gbest[g] = (sc, ev, ensp_r)
            added = 0
            for rk, (g, (sc, ev, ensp_r)) in enumerate(
                    sorted(gbest.items(), key=lambda kv: (-kv[1][0], kv[0]))[:a.topn_blast], 1):
                queries = []
                lg = pro.longest.get(g)
                if lg:
                    queries.append((lg, "longest"))
                if ensp_r != lg:
                    queries.append((ensp_r, "besthit"))
                for ensp, role in queries:
                    row = dict(locus_id=lid, chrom=chrom, start=s, end=e, locus_bp=e - s + 1,
                               gene_rank=1000 + rk, gene_key=g, mm_bits="NA", mm_evalue="NA",
                               mm_nhits=0, is_incumbent_gene=0, added_by_fiat=0,
                               query_ensp=ensp, query_role=role,
                               plen=len(pro.seq.get(ensp, "")),
                               n_ensp_at_locus=by[lid][0]["n_ensp_at_locus"],
                               n_genes_at_locus=by[lid][0]["n_genes_at_locus"],
                               source="blast")
                    o.write("\t".join(str(row.get(c, "")) for c in cols) + "\n")
                    n_add += 1
                added += 1
            n_loci_add += added > 0
    print(f"[blast-source] added {n_add:,} query rows over {n_loci_add} loci -> {a.out}")


# =============================================================================== homology
HOM_COLS = ["locus_id", "incumbent_ensp", "query_ensp", "sw_pident", "sw_alnlen", "sw_evalue", "sw_bits"]
_W = {}                                     # worker state, set by the Pool initializers


def _init_homology(cand, tmpd, prot_path):
    _W.update(cand=cand, tmpd=tmpd, pro=Proteome(prot_path))


def homology_one(lid):
    """ssearch36 -m 8: the incumbent protein (query) against every distinct candidate protein at the locus (library)."""
    rows, pro = _W["cand"][lid], _W["pro"]
    inc = next((r["query_ensp"] for r in rows
                if r["is_incumbent_gene"] == "1" and r["query_role"] == "incumbent"), "")
    if not inc:
        inc = next((r["query_ensp"] for r in rows if r["is_incumbent_gene"] == "1"), "")
    if not inc or inc not in pro.seq:
        return lid, []
    tmp = tempfile.mkdtemp(prefix=f"hom_{lid}_", dir=_W["tmpd"])
    with open(f"{tmp}/q.fa", "w") as fh:
        fh.write(f">{inc}\n{pro.seq[inc]}\n")
    seen = set()
    with open(f"{tmp}/lib.fa", "w") as fh:
        for r in rows:
            e = r["query_ensp"]
            if e in seen or e not in pro.seq:
                continue
            seen.add(e)
            fh.write(f">{e}\n{pro.seq[e]}\n")
    out = []
    try:
        for f in ssearch36_m8("q.fa", "lib.fa", cwd=tmp, timeout=1800) or []:         # None = timeout -> no rows
            out.append(dict(locus_id=lid, incumbent_ensp=inc, query_ensp=f[1],
                            sw_pident=f[2], sw_alnlen=f[3], sw_evalue=f[10], sw_bits=f[11]))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return lid, out


def cmd_homology(a, C, SEL):
    cand = collections.defaultdict(list)
    for r in read_tsv(a.candidates):
        cand[r["locus_id"]].append(r)
    loci = sorted(cand)
    os.makedirs(a.tmpdir, exist_ok=True)
    outp = f"{SEL}/results/homology_{a.tag}.tsv"
    os.makedirs(os.path.dirname(outp), exist_ok=True)
    n = 0
    with open(outp, "w") as o:
        o.write("\t".join(HOM_COLS) + "\n")
        with Pool(a.workers, initializer=_init_homology, initargs=(cand, a.tmpdir, C["PROTEOME_FA"])) as p:
            for lid, rows in p.imap(homology_one, loci, chunksize=1):
                for r in rows:
                    o.write("\t".join(r[c] for c in HOM_COLS) + "\n")
                    n += 1
    print(f"[homology] {len(loci)} loci, {n:,} candidate-vs-incumbent SW alignments -> {outp}")


# =============================================================================== genewise
GW_COLS = ["locus_id", "chrom", "start", "end", "locus_bp", "gene_rank", "gene_key",
           "mm_bits", "mm_evalue", "source", "is_incumbent_gene", "added_by_fiat", "query_ensp",
           "query_role", "plen", "window_rule", "win_start", "win_end", "window_bp",
           "block", "bits", "qstart", "qend", "q_aln_aa", "tstart", "tend", "gw_strand",
           "pred_start", "pred_end", "pred_bp", "overlap_bp", "frac_locus_covered",
           "frac_pred_in_locus", "pep_len", "secs", "note"]


def _init_genewise(cfg, cand, C):
    _W.update(cfg=cfg, cand=cand, C=C, pro=Proteome(C["PROTEOME_FA"]))


def score_locus(lid):
    """GeneWise of every query protein of one locus on the SAME fixed window; one row per SUMLINE block, a failure row
    (bits=NA, note = no_protein | no_hit | timeout | crash_both | pep_crash_sum_only) per query without a block."""
    cfg, C, pro, rows = _W["cfg"], _W["C"], _W["pro"], _W["cand"][lid]
    chrom = rows[0]["chrom"]
    s, e = int(rows[0]["start"]), int(rows[0]["end"])
    ch = bare(chrom)
    tmp = tempfile.mkdtemp(prefix=f"gw_{lid}_", dir=cfg["tmpdir"])
    out = []
    dna_cache = {}
    try:
        for r in rows:
            ensp = r["query_ensp"]
            seq = pro.seq.get(ensp, "")
            if not seq:
                out.append(dict(r, bits="NA", note="no_protein"))
                continue
            w0, w1 = window_fixed(s, e, cfg["pad"], max_bp=cfg["max_window"])
            key = (w0, w1)
            if key not in dna_cache:
                p = f"{tmp}/{w0}_{w1}.dna"
                with open(p, "w") as fh:
                    fh.write(faidx_raw(C.genome_fa(ch), f"{ch}:{w0}-{w1}"))
                dna_cache[key] = p
            dna = dna_cache[key]
            pep = f"{tmp}/{ensp}.pep"
            with open(pep, "w") as fh:
                fh.write(f">{ensp}\n{seq}\n")
            t0 = time.time()
            status, hits, note = run_genewise_robust(pep, dna, timeout=cfg["timeout"])
            dt = time.time() - t0
            os.remove(pep)
            base = dict(r, window_rule=cfg["window"], win_start=w0, win_end=w1,
                        window_bp=w1 - w0 + 1, secs=round(dt, 2))
            if status != "ok":
                out.append(dict(base, bits="NA", note=note or status))
                continue
            for i, h in enumerate(hits):
                g0, g1, strand = map_to_genomic(w0, h["tstart"], h["tend"])
                ov = overlap_bp(g0, g1, s, e)
                out.append(dict(
                    base, block=i, bits=f"{h['bits']:.2f}", note=note,
                    qstart=h["qstart"], qend=h["qend"],
                    q_aln_aa=abs(h["qend"] - h["qstart"]) + 1,
                    tstart=h["tstart"], tend=h["tend"], gw_strand=strand,
                    pred_start=g0, pred_end=g1, pred_bp=g1 - g0 + 1,
                    overlap_bp=ov,
                    frac_locus_covered=round(ov / (e - s + 1), 4),
                    frac_pred_in_locus=round(ov / (g1 - g0 + 1), 4),
                    pep=h["pep"], pep_len=len(h["pep"])))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return lid, out


def cmd_genewise(a, C, SEL):
    cand = collections.defaultdict(list)
    for r in read_tsv(a.candidates):
        cand[r["locus_id"]].append(r)
    loci = sorted(cand)
    nq = sum(len(v) for v in cand.values())
    print(f"[genewise] {len(loci)} loci, {nq:,} (locus, query-protein) pairs; "
          f"window={a.window} pad={a.pad} max_window={a.max_window} workers={a.workers}",
          flush=True)

    os.makedirs(a.tmpdir, exist_ok=True)
    cfg = dict(window=a.window, pad=a.pad, timeout=a.timeout, tmpdir=a.tmpdir, max_window=a.max_window)
    outp = f"{SEL}/results/genewise_{a.tag}.tsv"
    faP = f"{SEL}/results/genewise_{a.tag}.pep.fa"
    os.makedirs(os.path.dirname(outp), exist_ok=True)
    t0 = time.time()
    done = 0
    notes = collections.Counter()
    nblocks = 0
    with open(outp, "w") as o, open(faP, "w") as fa:
        o.write("\t".join(GW_COLS) + "\n")
        with Pool(a.workers, initializer=_init_genewise, initargs=(cfg, cand, C)) as p:
            for lid, rows in p.imap(score_locus, loci, chunksize=1):
                done += 1
                for r in rows:
                    o.write("\t".join(str(r.get(c, "")) for c in GW_COLS) + "\n")
                    if r.get("bits") == "NA":
                        notes["FAIL:" + str(r.get("note"))] += 1
                    else:
                        nblocks += 1
                        if r.get("note"):
                            notes[r["note"]] += 1
                    if r.get("pep"):
                        fa.write(f">{lid}|{r['query_ensp']}|{r['block']}\n{r['pep']}\n")
                if done % 25 == 0 or done == len(loci):
                    print(f"[genewise] {done}/{len(loci)} loci  ({time.time()-t0:.0f}s)", flush=True)
    print(f"[genewise] scored blocks={nblocks:,}  failures={dict(notes)}  "
          f"wall={time.time()-t0:.0f}s")
    print(f"[genewise] -> {outp}\n[genewise] -> {faP}")


# =============================================================================== select
RULES = ["bits", "bits_per_pep", "bits_per_alnres", "bits_ka", "mmseqs_bits", "incumbent"]
BASE_OF = {"none": "none", "any": "any", "half": "half",
           "anyfam": "any", "halffam": "half",
           "anyfam2": "any", "halffam2": "half",
           "anyfpl": "any", "anyfam2fpl": "any", "anyfam2fplc": "any"}
FAM_GATES = {"anyfam", "halffam", "anyfam2", "halffam2", "anyfam2fpl", "anyfam2fplc"}
LIFT_GATES = {"anyfam2", "halffam2", "anyfam2fpl", "anyfam2fplc"}
FPL_ALL = {"anyfpl", "anyfam2fpl"}          # every gene's blocks must be in-locus
FPL_CHALLENGER = {"anyfam2fplc"}            # only challengers' blocks must be
GATES = list(BASE_OF)
SIG = 25.0                                  # the pipeline's own significance floor (GeneWise bits)

SEL_COLS = ["locus_id", "chrom", "start", "end", "locus_bp", "rule", "gate", "margin",
            "selected_gene", "selected_ensp", "selected_role", "selected_source",
            "selected_score", "selected_bits", "selected_q_aln_aa", "selected_pep_len",
            "selected_frac_locus_covered", "selected_frac_pred_in_locus",
            "selected_pred_start", "selected_pred_end", "window_bp", "selected_note",
            "incumbent_gene", "incumbent_ensp", "incumbent_score", "incumbent_bits",
            "incumbent_frac_locus_covered", "incumbent_frac_pred_in_locus",
            "changed", "abstain", "margin_blocked", "fam_lifted", "n_genes_scored",
            "n_genes_gated_out", "top_tie_n", "runner_up_gene", "runner_up_score",
            "selected_block", "incumbent_sel_ensp", "incumbent_block", "incumbent_pep_len"]


def block_score(r, rule):
    """Score one SUMLINE block under one rule; None if the rule is undefined for it.
    bits = raw GeneWise bits (also the block choice of `incumbent`); bits_per_pep = bits / predicted peptide length;
    bits_per_alnres = bits / aligned query residues; bits_ka = bits - log2(plen * window_bp); mmseqs_bits = the seed's bitscore."""
    if rule == "mmseqs_bits":
        return float(r["mm_bits"]) if r["mm_bits"] not in ("", "NA") else None
    if r["bits"] in ("", "NA"):
        return None
    b = float(r["bits"])
    if rule in ("bits", "incumbent"):
        return b
    if rule == "bits_per_pep":
        n = int(r["pep_len"]) if r["pep_len"] not in ("", "NA") else 0
        return b / n if n else None
    if rule == "bits_per_alnres":
        n = int(r["q_aln_aa"]) if r["q_aln_aa"] not in ("", "NA") else 0
        return b / n if n else None
    if rule == "bits_ka":
        return b - math.log2(max(1, int(r["plen"])) * max(1, int(r["window_bp"])))
    raise KeyError(rule)


def passes_base(r, base):
    """Locus gates: none | any (predicted interval overlaps the locus) | half (covers >= 50 % of it)."""
    if base == "none":
        return True
    if r["overlap_bp"] in ("", "NA"):
        return False
    if base == "any":
        return int(r["overlap_bp"]) >= 1
    if base == "half":
        return float(r["frac_locus_covered"]) >= 0.5
    raise KeyError(base)


def fpl_ok(r, min_fpl):
    """The block's predicted object is at least min_fpl inside the locus."""
    if r["frac_pred_in_locus"] in ("", "NA"):
        return False
    return float(r["frac_pred_in_locus"]) >= min_fpl


def cmd_select(a, C, SEL):
    margins = [float(x) for x in a.margins.split(",") if x.strip()]
    by = collections.defaultdict(list)
    for r in read_tsv(a.genewise):
        by[r["locus_id"]].append(r)

    fam = collections.defaultdict(dict)                 # {locus: {gene: is a family member of the incumbent}}
    if a.homology:
        pro = Proteome(C["PROTEOME_FA"])
        bestE = collections.defaultdict(dict)
        for r in read_tsv(a.homology):
            g = pro.gene_key(r["query_ensp"])
            try:
                x = float(r["sw_evalue"])
            except ValueError:
                continue
            if g not in bestE[r["locus_id"]] or x < bestE[r["locus_id"]][g]:
                bestE[r["locus_id"]][g] = x
        for lid, d in bestE.items():
            for g, x in d.items():
                fam[lid][g] = x <= a.fam_evalue
        print(f"[select] homology for {len(fam)} loci; family iff ssearch36 E <= {a.fam_evalue:g}; "
              f"fam2 override ratio R = {a.fam_override_ratio:g}; min_fpl = {a.min_fpl:g}")
    gates = GATES if a.homology else [g for g in GATES if g not in FAM_GATES]

    outp = a.out or f"{SEL}/results/selection_{a.tag}.tsv"
    os.makedirs(os.path.dirname(os.path.abspath(outp)), exist_ok=True)
    n = 0
    with open(outp, "w") as o:
        o.write("\t".join(SEL_COLS) + "\n")
        for lid in sorted(by):
            rs = by[lid]
            meta = rs[0]
            inc_gene = next((r["gene_key"] for r in rs if r["is_incumbent_gene"] == "1"), "")
            inc_ensp = next((r["query_ensp"] for r in rs if r["is_incumbent_gene"] == "1"
                             and r["query_role"] == "incumbent"), "") \
                or next((r["query_ensp"] for r in rs if r["is_incumbent_gene"] == "1"), "")
            famok = fam.get(lid, {})

            for gate in gates:
                base = BASE_OF[gate]
                surv = [r for r in rs if passes_base(r, base)]
                if gate in FPL_ALL:                     # the fpl gates drop out-of-locus blocks before anything else
                    surv = [r for r in surv if fpl_ok(r, a.min_fpl)]
                elif gate in FPL_CHALLENGER:
                    surv = [r for r in surv
                            if r["gene_key"] == inc_gene or fpl_ok(r, a.min_fpl)]
                # raw bits per gene under the base gate: the incumbent reference and lift clause L2 share ONE scale
                raw = {}
                for r in surv:
                    b = block_score(r, "bits")
                    if b is None:
                        continue
                    if r["gene_key"] not in raw or b > raw[r["gene_key"]]:
                        raw[r["gene_key"]] = b
                inc_raw = raw.get(inc_gene)
                inc_sig = inc_raw is not None and inc_raw >= SIG

                if gate in FAM_GATES:
                    lift_all = (gate in LIFT_GATES) and not inc_sig          # clause L1: no significant incumbent block
                    thr = a.fam_override_ratio * max(inc_raw if inc_raw is not None else 0.0, SIG)

                    def allowed(g, _lift=lift_all, _thr=thr, _gate=gate):
                        if g == inc_gene or famok.get(g, False) or _lift:
                            return True
                        if _gate in LIFT_GATES:                              # clause L2: bits >= R * max(inc bits, SIG)
                            return raw.get(g, float("-inf")) >= _thr
                        return False
                else:
                    lift_all = False

                    def allowed(g):                                          # noqa: E306
                        return True

                for rule in RULES:
                    best = {}
                    genes_seen = set()
                    for r in surv:
                        genes_seen.add(r["gene_key"])
                        if not allowed(r["gene_key"]):
                            continue
                        sc = block_score(r, rule)
                        if sc is None:
                            continue
                        g = r["gene_key"]
                        if g not in best or sc > best[g][0]:
                            best[g] = (sc, r)
                    inc = best.get(inc_gene)
                    order = sorted(best.items(), key=lambda kv: (-kv[1][0], kv[0]))
                    for margin in margins:
                        blocked = 0
                        ties, run_g, run_s = 0, "", ""
                        if rule == "incumbent":
                            pick_g, pick = inc_gene, inc
                            ties = 1 if inc else 0
                        elif not order:
                            pick_g, pick = inc_gene, inc
                        else:
                            top = order[0]
                            ties = sum(1 for _, v in order if abs(v[0] - top[1][0]) < 1e-9)
                            run_g = order[1][0] if len(order) > 1 else ""
                            run_s = f"{order[1][1][0]:.4f}" if len(order) > 1 else ""
                            if top[0] != inc_gene and inc is not None and margin > 0 \
                                    and top[1][0] < inc[0] + margin:
                                pick_g, pick, blocked = inc_gene, inc, 1
                            else:
                                pick_g, pick = top[0], top[1]
                        abstain = int(pick is None)
                        if pick is None and a.fallback == "incumbent":
                            pick_g = inc_gene
                        sc, pr = pick if pick else (float("nan"), {})
                        o.write("\t".join(str(x) for x in [
                            lid, meta["chrom"], meta["start"], meta["end"], meta["locus_bp"],
                            rule, gate, margin,
                            pick_g, pr.get("query_ensp", ""), pr.get("query_role", ""),
                            pr.get("source", ""),
                            (f"{sc:.4f}" if sc == sc else "NA"),
                            pr.get("bits", "NA"), pr.get("q_aln_aa", ""),
                            pr.get("pep_len", ""), pr.get("frac_locus_covered", ""),
                            pr.get("frac_pred_in_locus", ""), pr.get("pred_start", ""),
                            pr.get("pred_end", ""),
                            pr.get("window_bp", meta.get("window_bp", "")),
                            pr.get("note", ""),
                            inc_gene, inc_ensp,
                            (f"{inc[0]:.4f}" if inc else "NA"),
                            (inc[1]["bits"] if inc else "NA"),
                            (inc[1]["frac_locus_covered"] if inc else ""),
                            (inc[1]["frac_pred_in_locus"] if inc else ""),
                            int(bool(pick_g) and pick_g != inc_gene), abstain, blocked,
                            int(lift_all), len(best), len(genes_seen) - len(best),
                            ties, run_g, run_s,
                            pr.get("block", ""),
                            (inc[1]["query_ensp"] if inc else ""),
                            (inc[1].get("block", "") if inc else ""),
                            (inc[1].get("pep_len", "") if inc else "")]) + "\n")
                        n += 1
    print(f"[select] wrote {n:,} (locus, rule, gate, margin) selections -> {outp}")
    print(f"[select] rules={RULES}\n[select] gates={gates}\n[select] margins={margins} "
          f"fallback={a.fallback}")


# =============================================================================== cap-binding
def cmd_cap_binding(a, C, SEL):
    """A locus binds when (end-start)//2 + pad > (max_window-1)//2: the window would sit inside the locus."""
    span = {}
    for r in read_tsv(a.candidates):
        span.setdefault(r["locus_id"], (r["chrom"], int(r["start"]), int(r["end"])))
    bind = []
    for lid, (c, s, e) in sorted(span.items()):
        half = (e - s) // 2 + a.pad
        if half > (a.max_window - 1) // 2:
            w0, w1 = window_fixed(s, e, a.pad, a.max_window)
            bind.append((lid, c, e - s + 1, w1 - w0 + 1, round((w1 - w0 + 1) / (e - s + 1), 3)))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w") as o:
        for x in bind:
            o.write(x[0] + "\n")
    print(f"[cap-binding] cap {a.max_window} at pad {a.pad} binds on {len(bind)}/{len(span)} loci "
          f"(locus > {a.max_window - 1 - 2 * a.pad} bp):")
    for lid, c, lb, wb, frac in bind:
        print(f"      {lid}\t{c}\tlocus {lb:,} bp\twindow {wb:,} bp\tmax frac_locus_covered {frac}")
    print(f"[cap-binding] -> {a.out}")


# =============================================================================== CLI
def build_parser(scope_chroms):
    ap = argparse.ArgumentParser(prog="select_templates.py",
                                 description="the reparent selector: candidates -> blast-source -> homology -> genewise -> select (+ cap-binding)")
    sub = ap.add_subparsers(dest="cmd", required=True, metavar="<subcommand>")

    p = sub.add_parser("candidates", help="MMseqs2 hits -> top-N candidate genes per locus")
    p.add_argument("--tier", default="M", choices=["M", "B", "all"])
    p.add_argument("--chroms", default=None,
                   help="space-separated bare chromosome names to process; default = every chromosome in scope.config "
                        f"({' '.join(scope_chroms)})")
    p.add_argument("--flank", type=int, default=1000, help="bp added on each side of the candidate locus before intersecting hits")
    p.add_argument("--topn", type=int, default=15, help="candidate GENES kept per locus")
    p.add_argument("--locus-span", default="merged_blind", choices=["rep", "merged_blind"],
                   help="`rep` = the representative candidate's interval; `merged_blind` (the PRIMARY) grows it over ANY "
                        "candidate row within --merge-gap on coordinates alone, never by locus_id")
    p.add_argument("--merge-gap", type=int, default=1000)
    p.add_argument("--out", default=None, help="default <selector>/results/candidates_tier<T>_flank<F>_n<N>.tsv")
    p.set_defaults(func=cmd_candidates)

    p = sub.add_parser("blast-source", help="add the TBLASTN raw-hit genes the MMseqs2 source missed")
    p.add_argument("--candidates", required=True)
    p.add_argument("--flank", type=int, default=1000)
    p.add_argument("--topn-blast", type=int, default=15)
    p.add_argument("--blast-bed", default="", help="TBLASTN hit BED (chrom start end ENSP evalue ... score); default RESCUE_BLAST_BED")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_blast_source)

    p = sub.add_parser("homology", help="ssearch36 of the incumbent protein against the candidate proteins (per locus)")
    p.add_argument("--candidates", required=True)
    p.add_argument("--tag", required=True, help="writes <selector>/results/homology_<tag>.tsv")
    p.add_argument("--workers", type=int, default=DEFAULT_WORKERS)
    p.add_argument("--tmpdir", default=DEFAULT_TMPDIR)
    p.set_defaults(func=cmd_homology)

    p = sub.add_parser("genewise", help="GeneWise of every (locus, query protein) pair on one fixed window")
    p.add_argument("--candidates", required=True)
    p.add_argument("--window", default="fixed", choices=["fixed"],
                   help="locus midpoint +/- ((end-start)//2 + PAD), capped at --max-window bp; parent-independent")
    p.add_argument("--pad", type=int, default=2000)
    p.add_argument("--max-window", type=int, default=35001, help="cap on the fixed window in bp")
    p.add_argument("--timeout", type=int, default=900, help="seconds per genewise call")
    p.add_argument("--workers", type=int, default=DEFAULT_WORKERS)
    p.add_argument("--tag", required=True, help="writes <selector>/results/genewise_<tag>.tsv and .pep.fa")
    p.add_argument("--tmpdir", default=DEFAULT_TMPDIR)
    p.set_defaults(func=cmd_genewise)

    p = sub.add_parser("select", help="one row per (locus, rule, gate, margin); PRIMARY = bits / anyfam2 / margin 0")
    p.add_argument("--genewise", required=True)
    p.add_argument("--tag", required=True, help="writes <selector>/results/selection_<tag>.tsv")
    p.add_argument("--margins", default="0", help="comma-separated margins a challenger must beat the incumbent by")
    p.add_argument("--homology", default="", help="the homology table; without it the family gates are not emitted")
    p.add_argument("--fam-evalue", type=float, default=1e-3,
                   help="ssearch36 E at or below which a candidate counts as a family member of the incumbent")
    p.add_argument("--fam-override-ratio", type=float, default=2.0,
                   help="fam2 lift clause L2: a non-family challenger may still win if its raw bits >= R * max(incumbent bits, 25)")
    p.add_argument("--min-fpl", type=float, default=0.5, help="frac_pred_in_locus threshold of the *fpl gates")
    p.add_argument("--fallback", default="incumbent", choices=["incumbent", "none"])
    p.add_argument("--out", default="")
    p.set_defaults(func=cmd_select)

    p = sub.add_parser("cap-binding", help="the loci where the fixed-window cap binds")
    p.add_argument("--candidates", required=True)
    p.add_argument("--pad", type=int, default=2000)
    p.add_argument("--max-window", type=int, default=35001)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_cap_binding)
    return ap


def main(argv=None):
    if not os.environ.get("RESCUE_INPUTS"):
        raise SystemExit(INPUTS_MSG)
    C = config.load()
    SEL = os.environ.get("RESCUE_SELECTOR_OUT") or os.path.join(C["RESCUE_RESULTS"], "selector")
    a = build_parser(C.scope_chromosomes()).parse_args(argv)
    a.func(a, C, SEL)


if __name__ == "__main__":
    main()
