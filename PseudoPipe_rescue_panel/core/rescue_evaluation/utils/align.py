"""Alignment tools of the chain.

identity              Biopython local alignment (BLOSUM62, open -11 / extend -1): identities / aligned residue pairs (Gate P)
SUMLINE, run_genewise, run_genewise_robust, window_fixed, map_to_genomic, overlap_bp   -- GeneWise with the production flags
ssearch36_m8          one Smith-Waterman search in BLAST tabular format (family homology)
run_tfasty36, tfasty_features, ident_F_from_pair, od18_rule   -- the production TFASTY36 + parser (OD-18 parent-CDS guard)

FASTA36 statistics are made deterministic with `-z 3` (Altschul-Gish parameters): the installed FASTA36 36.3.8g estimates the
statistics of libraries under 500 sequences from clock-seeded shuffles, so E-values and bit scores of the legacy calls differed
between identical runs.  FASTA_STATS overrides the flags (empty = the legacy shuffled statistics).
"""
import os
import re
import subprocess
import sys
import tempfile

FASTA_STATS = os.environ["FASTA_STATS"].split() if "FASTA_STATS" in os.environ else ["-z", "3"]

# ------------------------------------------------------------------ Biopython identity (Gate P)
_AL = None


def _aligner():
    global _AL, _ALPHABET
    if _AL is None:
        from Bio import Align
        from Bio.Align import substitution_matrices
        _AL = Align.PairwiseAligner()
        _AL.substitution_matrix = substitution_matrices.load("BLOSUM62")
        _AL.open_gap_score, _AL.extend_gap_score, _AL.mode = -11, -1, "local"
        _ALPHABET = set(_AL.substitution_matrix.alphabet)        # ARNDCQEGHILKMFPSTWYVBZX*
    return _AL


def identity(pep, prot):
    """GeneWise peptide vs its parent protein; 'X', '*' and non-matrix letters (lowercase 'x') are dropped from the peptide,
    non-matrix residues of the parent (selenocysteine 'U') become 'X'; nan when nothing aligns."""
    al = _aligner()
    pep = pep.replace("X", "").replace("*", "")
    pep = "".join(c for c in pep if c in _ALPHABET)
    prot = "".join(c if c in _ALPHABET else "X" for c in prot)
    if not pep or not prot:
        return float("nan")
    a = al.align(pep, prot)[0]
    idn = pairs = 0
    for (s0, e0), (s1, e1) in zip(*a.aligned):
        for i in range(e0 - s0):
            pairs += 1
            idn += pep[s0 + i] == prot[s1 + i]
    return idn / pairs if pairs else float("nan")


# ------------------------------------------------------------------ GeneWise
# seven groups of the -sum line: 1 bits  2 query  3 qstart  4 qend  5 target  6 tstart  7 tend
SUMLINE = re.compile(r"^\s*(-?\d+\.\d+)\s+(\S+)\s+(\d+)\s+(\d+)\s+(\S+)\s+(\d+)\s+(\d+)")


def window_fixed(s, e, half_pad, max_bp=35001):
    """Parent-independent window: locus midpoint +/- ((e-s)//2 + half_pad), total capped at max_bp."""
    half = min((e - s) // 2 + half_pad, (max_bp - 1) // 2)
    c = (s + e) // 2
    return max(1, c - half), c + half


def run_genewise(pep_path, dna_path, timeout=600, with_pep=True):
    """genewise with the production flags.  Returns (status, hits); status ok | no_hit | timeout | crash.
    hits = one dict per SUMLINE block (bits query qstart qend target tstart tend pep); a SUMLINE without a peptide block still counts."""
    cmd = ["genewise", pep_path, dna_path, "-init", "local", "-subs", "1e-03", "-indel", "1e-03", "-nosplice_gtag", "-both"]
    if with_pep:
        cmd.append("-pep")
    cmd += ["-sum", "-quiet"]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return "timeout", []
    hits, cur, coll, buf = [], None, False, []
    for ln in r.stdout.splitlines():
        m = SUMLINE.match(ln)
        if m:
            cur = dict(bits=float(m.group(1)), query=m.group(2), qstart=int(m.group(3)), qend=int(m.group(4)),
                       target=m.group(5), tstart=int(m.group(6)), tend=int(m.group(7)), pep="")
            continue
        if ln.startswith(">") and ln.rstrip().endswith(".pep"):
            coll, buf = True, []
            continue
        if coll:
            if ln.startswith("//"):
                coll = False
                if cur is not None:
                    cur["pep"] = "".join(buf)
                    hits.append(cur)
                    cur = None
            else:
                buf.append(ln.strip())
    if cur is not None:
        hits.append(cur)
    if hits:
        return "ok", hits
    return ("crash" if r.returncode != 0 else "no_hit"), []


def run_genewise_robust(pep_path, dna_path, timeout=600):
    """`-pep` first; on an abort the same window WITHOUT `-pep`.  Returns (status, hits, note) with note in
    '' | pep_crash_sum_only | crash_both."""
    st, hits = run_genewise(pep_path, dna_path, timeout=timeout, with_pep=True)
    if st != "crash":
        return st, hits, ""
    st2, hits2 = run_genewise(pep_path, dna_path, timeout=timeout, with_pep=False)
    if st2 == "crash":
        return "crash", [], "crash_both"
    return st2, hits2, "pep_crash_sum_only"


def map_to_genomic(win_start, tstart, tend):
    """DNA-window coordinates (1-based) back to genomic 1-based inclusive; a reverse-strand hit reports tstart > tend."""
    lo, hi = (tstart, tend) if tstart <= tend else (tend, tstart)
    return win_start + lo - 1, win_start + hi - 1, ("-" if tstart > tend else "+")


def overlap_bp(a1, a2, b1, b2):
    return max(0, min(a2, b2) - max(a1, b1) + 1)


# ------------------------------------------------------------------ ssearch36
def ssearch36_m8(query_fa, lib_fa, cwd, timeout=1800):
    """ssearch36 -m 8 of one query against a small library; run from `cwd` with RELATIVE file names (FASTA36 truncates long
    absolute paths).  Returns the tabular lines (list of 12-field lists) or None on a timeout."""
    cmd = ["ssearch36", "-m", "8", "-E", "10000", "-d", "0", "-T", "1", *FASTA_STATS, query_fa, lib_fa]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, cwd=cwd, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None
    rows = []
    for ln in r.stdout.splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        f = ln.split("\t")
        if len(f) >= 12:
            rows.append(f)
    return rows


# ------------------------------------------------------------------ TFASTY36 (OD-18 guard)
_STAGE = None


def _stage_modules():
    """The production TFASTY parser and the frozen ident_F estimator live with the sequence stage (stages 7-14)."""
    global _STAGE
    if _STAGE is None:
        d = os.environ.get("Pseudopipe_rescue_STAGES714_MODULES")
        if not d and os.environ.get("Pseudopipe_rescue_HOME"):
            d = os.path.join(os.environ["Pseudopipe_rescue_HOME"], "core", "sequence_alignment", "tfasty_stages_7_14", "modules")
        if not d or not os.path.isdir(d):
            raise SystemExit("[align] set Pseudopipe_rescue_STAGES714_MODULES (or Pseudopipe_rescue_HOME) to the tfasty_stages_7_14/modules directory")
        if d not in sys.path:
            sys.path.insert(0, d)
        from cleanup_fasta1 import FastaCleanup1
        import parse_fasta_alignment as pfa
        _STAGE = dict(clean=FastaCleanup1(), parser=pfa.FastaAlignmentParser())
    return _STAGE


BLOCK_RE = re.compile(r"\n(?=>>seq_\d+)")


def run_tfasty36(protein_seq, dna_seq, protein_id="query", dna_id="target", timeout=300):
    """tfasty36 -m 10 (plus the deterministic statistics flags) on one protein / DNA pair; stdout or None on failure."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".fa", delete=False) as pf:
        pf.write(f">{protein_id}\n{protein_seq}\n")
    with tempfile.NamedTemporaryFile(mode="w", suffix=".fa", delete=False) as df:
        df.write(f">{dna_id}\n{dna_seq}\n")
    try:
        r = subprocess.run(["tfasty36", "-m", "10", *FASTA_STATS, pf.name, df.name], capture_output=True, text=True, timeout=timeout)
        return r.stdout if r.returncode == 0 else None
    except Exception as e:                          # noqa: BLE001 -- the production parser swallowed every error the same way
        print(f"Error running tfasty36: {e}")
        return None
    finally:
        for p in (pf.name, df.name):
            try:
                os.unlink(p)
            except OSError:
                pass


def ident_F_from_pair(q, m):
    """The frozen ident_F estimator on one aligned pair: fragment-weighted identity over cleanup_alignment fragments."""
    clean = _stage_modules()["clean"]
    frags = clean.cleanup_alignment(q, m)
    if not frags:
        return None, 0
    tot = num = 0
    for s, e in frags:
        qq, mm = q[s:e], m[s:e]
        idn, ov = clean.check_identity_overlap(qq, mm)
        w = len(mm)
        tot += w
        num += w * ((idn / ov) if ov else 0.0)
    return (num / tot if tot else 0.0), len(frags)


EMPTY_FEATURES = dict(ident_w="", n_stops="", n_shifts="", n_gaps="", ident_F_obj="", n_frag_obj="", aln_len_obj="", tfasty_status="")


def tfasty_features(parent_seq, chrom, start, end, ensp, genome_fa_pattern):
    """TFASTY36 of the parent protein against the object's genomic footprint [start, end] (1-based inclusive, both strands):
    ident_w = sw_ident of the best block; stops/shifts/gaps counted on the translated target; ident_F_obj on the same pair."""
    out = dict(EMPTY_FEATURES)
    if not parent_seq:
        out["tfasty_status"] = "no_parent_seq"
        return out
    from .seq import faidx_seq
    ch = str(chrom).replace("chr", "")
    dna = faidx_seq(genome_fa_pattern.format(chrom=ch), f"{ch}:{int(start)}-{int(end)}")
    if not dna:
        out["tfasty_status"] = "no_dna"
        return out
    o = run_tfasty36(parent_seq, dna, str(ensp).split(".")[0], "seq_0")
    blocks = [b for b in BLOCK_RE.split(o or "") if b.startswith(">>seq_")]
    if not blocks:
        out["tfasty_status"] = "no_alignment"
        return out
    d = _stage_modules()["parser"].parse_tfasty_output(blocks[0])
    if not d:
        out["tfasty_status"] = "parse_failed"
        return out
    q = "".join(x.strip() for x in d.get("query_seq", []))
    m = "".join(x.strip() for x in d.get("match_seq", []))
    out.update(ident_w=(f"{d['identity']:.3f}" if d.get("identity") is not None else ""),
               n_stops=m.count("*") + m.count("X") + m.count("x"), n_shifts=m.count("/") + m.count("\\"),
               n_gaps=m.count("-"), aln_len_obj=len(m), tfasty_status="ok")
    if q and len(q) == len(m):
        v, nf = ident_F_from_pair(q, m)
        out.update(ident_F_obj=(f"{v:.3f}" if v is not None else ""), n_frag_obj=nf)
    return out


def od18_rule(object_in_parent_gene, n_stops, n_shifts, ident_w, max_ident=0.90):
    """OD-18 parent-CDS exon guard: REMOVE iff object_in_parent_gene == 1 AND n_stops == 0 AND n_shifts == 0 AND ident_w > max_ident."""
    try:
        return int(str(object_in_parent_gene) == "1" and int(n_stops) == 0 and int(n_shifts) == 0 and float(ident_w) > max_ident)
    except (TypeError, ValueError):
        return 0
