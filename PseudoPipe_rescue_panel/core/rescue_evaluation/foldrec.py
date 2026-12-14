"""Fold-recognition database search: the production CALL, ported verbatim.

Everything in the first half of this module is a byte-faithful port of
``analysis/ws1_rescue_pilot/assembled_pipeline/scripts/25_panel2_master_table.py``
so that a simulated model can be pushed through *exactly* the decision the real
pipeline makes.  ``tests/test_foldrec_parity.py`` proves the port by reproducing
all 1,001 production CALLs.

Three details are load-bearing and break silently if reimplemented rather than
copied:

1. ``list.sort`` is stable, so equal E-values break in file order, which is the
   ``cat hits_*.tsv`` glob order CATH50 -> PDB -> SwissProt (24_foldrec.sh:57).
   ``pandas.sort_values`` defaults to quicksort and would not reproduce it.
2. ``fnum``'s defaults are asymmetric: 1e9 for a bad E-value (pushed last),
   0.0 for a bad TM/fident (25_panel2_master_table.py:30-32, 47).
3. Foldability reads ``float(line[60:66])`` on CA ``ATOM`` records with a strict
   ``> 70`` (25_panel2_master_table.py:52-68).

The second half adds the two things the simulation needs on top: the upstream
coverage gate that produces the production ``PENDING`` state, and a
parent-family mask for the "what if the parent had gone extinct" sensitivity.
"""

import csv
from collections import defaultdict

# --------------------------------------------------------------------------
# Verbatim port of 25_panel2_master_table.py
# --------------------------------------------------------------------------

SIG = 1e-3                      # 25_panel2_master_table.py:27
TM_RESCUE = 0.50                # :76
CONF_PCT_MIN = 15               # :74
CONF_RUN_MIN = 50               # :74
PLDDT_CONFIDENT = 70            # :62  (strict >)

# Upstream fold gate -- 21_build_struct_panel.py:21,47-48, invoked as
# `21_build_struct_panel.py 0.5 1400` (assembled_pipeline/README.md:411).
MIN_COVERAGE = 0.50
MAX_PEPTIDE_LEN = 1400


def fnum(x, d=1e9):
    """25_panel2_master_table.py:30-32 -- note the asymmetric default."""
    try:
        return float(x)
    except Exception:
        return d


def foldrec_best(path, exclude_targets=None):
    """Best hit per query: min E-value pooled across ALL databases.

    Verbatim from 25_panel2_master_table.py:35-49, with one addition:
    ``exclude_targets`` drops targets before ranking, for the parent-masked arm.
    Because the search keeps weak hits (``-e 100 --max-seqs 2000``), the
    runners-up are already in the file and masking needs no re-search.
    """
    ex = set(exclude_targets or ())
    byq = defaultdict(list)
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["target"] in ex:
                continue
            byq[r["query"]].append(r)          # file order preserved
    out = {}
    for q, hits in byq.items():
        hits.sort(key=lambda r: fnum(r["evalue"]))   # stable -> CATH50 > PDB > SwissProt
        b = hits[0]
        out[q] = {"E": fnum(b["evalue"]), "tm": fnum(b["alntmscore"], 0.0),
                  "fident": fnum(b["fident"], 0.0), "target": b["target"],
                  "db": b["db"], "bits": fnum(b["bits"], 0.0),
                  "alnlen": fnum(b["alnlen"], 0.0), "tlen": fnum(b["tlen"], 0.0)}
    return out


def foldability(pdb_path):
    """conf_pct / longest confident run / mean pLDDT from CA B-factors.

    Verbatim from 25_panel2_master_table.py:52-68.
    """
    ca = []
    with open(pdb_path) as fh:
        for line in fh:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                ca.append(float(line[60:66]))
    if not ca:
        return None
    conf = sum(1 for b in ca if b > PLDDT_CONFIDENT)
    run = mx = 0
    for b in ca:
        if b > PLDDT_CONFIDENT:
            run += 1
            mx = max(mx, run)
        else:
            run = 0
    return {"len": len(ca), "conf_pct": 100 * conf / len(ca),
            "longest_run": mx, "mean_plddt": sum(ca) / len(ca)}


def call(fold, cf):
    """The production CALL -- verbatim from 25_panel2_master_table.py:71-80."""
    if fold is None:
        return "PENDING"
    if fold["conf_pct"] < CONF_PCT_MIN and fold["longest_run"] < CONF_RUN_MIN:
        return "DISORDERED"
    if cf and cf["E"] <= SIG and cf["tm"] >= TM_RESCUE:
        return "STRUCT_RESCUE"
    if cf and cf["E"] <= SIG:
        return "STRUCT_HIT"
    return "FOLDABLE_NO_HIT"


# --------------------------------------------------------------------------
# Simulation-side additions
# --------------------------------------------------------------------------

def struct_call(coverage, peptide_len, conf_pct, longest_run, db_E, db_tm,
                has_model=True, min_coverage=MIN_COVERAGE,
                max_peptide_len=MAX_PEPTIDE_LEN, min_peptide_len=30):
    """Would the real structural rescue panel have accepted this locus?

    Applies the production chain *including* the upstream gates, so the answer
    means "accepted by the panel" rather than "the CALL rule would have fired
    had the locus reached it".  The real pipeline's 816 PENDING loci are exactly
    the ones with coverage < 0.5 -- they are never folded at all.

    ``coverage`` is the simulation's ``pp_frac`` (query span / query length),
    the same quantity as the production GFF coverage the real gate reads.
    """
    if coverage is None or coverage != coverage:      # NaN -> cleanup1 produced nothing
        return "PENDING"
    if coverage < min_coverage:
        return "PENDING"
    if peptide_len is None or peptide_len != peptide_len:
        return "NO_PEPTIDE"
    if peptide_len < min_peptide_len:
        return "NO_PEPTIDE"
    if peptide_len > max_peptide_len:
        return "TOO_LONG"
    if not has_model:
        return "NOT_FOLDED"                            # bookkeeping; not a production state
    fold = {"conf_pct": conf_pct, "longest_run": longest_run}
    cf = None if (db_E is None or db_E != db_E) else {"E": db_E, "tm": db_tm}
    return call(fold, cf)


def parent_family_targets(path, parent_query, e_cut=SIG, min_fident=0.90):
    """Near-identical orthologs of the parent, defined from its own search.

    Data-driven: take the hits the *undecayed parent model* recovers at
    E <= e_cut with sequence identity >= min_fident.  Masking that set answers
    "what if the parent lineage had gone extinct but the wider fold family
    survived" -- the counterfactual that matters for re-parenting.

    The default 0.90 matters.  Dropping it to "everything significant" pulls in
    the entire EF-Tu / P-loop GTPase superfamily (3,746 targets for EF1a), which
    asks a much stronger question -- "what if this fold were absent from the PDB
    entirely" -- and is not what re-parenting means.  At 0.90 the EF1a set is 25
    targets, all genuine orthologs.

    P68104 is in AFDB-SwissProt, so the UNMASKED arm is the faithful one (real
    human parents and paralogs are in the database too); this is the sensitivity
    bound, not the primary result.
    """
    fam = set()
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if (r["query"] == parent_query and fnum(r["evalue"]) <= e_cut
                    and fnum(r["fident"], 0.0) >= min_fident):
                fam.add(r["target"])
    return fam


def summarise_calls(calls):
    """Count -> 'k RESCUE (pct), ...' with an explicit denominator.

    The simulation's per-timepoint n is ragged (3,3,3,3,3,5,6,... folded models),
    so a bare 'x/10' would be wrong.  Always print n.
    """
    from collections import Counter
    c = Counter(calls)
    n = len(calls)
    order = ["STRUCT_RESCUE", "STRUCT_HIT", "FOLDABLE_NO_HIT", "DISORDERED",
             "PENDING", "NO_PEPTIDE", "TOO_LONG", "NOT_FOLDED"]
    parts = [f"{c[k]} {k.replace('STRUCT_', '')} ({100 * c[k] / n:.0f}%)"
             for k in order if c[k]]
    return f"n={n}: " + ", ".join(parts) if n else "n=0"
