# Validation: does the Python 3 port reproduce legacy PseudoPipe?

This document records the evidence that `PseudoPipe2.0` (Python 3) produces the same
pseudogene calls as the original Python 2 pipeline, and characterises the small number of
calls that differ and why.

**Summary.** On a genome-wide GRCh38 run of 17,734 pseudogene calls, with the alignment
program's random seed held fixed so that it is not a variable:

- the Python 2 benchmark reproduces legacy PseudoPipe **exactly** — every call, and every
  intermediate file byte for byte, on all 24 chromosomes and both strands, at two
  independent seeds;
- the Python 3 port agrees with legacy PseudoPipe on **17,731 of 17,734 calls (99.983%)**;
- the three differing lines are ties between indistinguishable candidates, not differences
  in algorithm.

## Design

Three arms were run from identical inputs, so that any difference is attributable to the
code and not to the data:

| Arm | Code | Language |
|---|---|---|
| `v1` | `PseudoPipe1.0` — byte-identical to the `ppipe.tar.gz` release from pseudogene.org | Python 2 |
| `bench` | `PseudoPipe_benchmark` — v1 logic, print statements translated | Python 2 |
| `v2` | `PseudoPipe2.0` | Python 3 |

Shared inputs for every arm: the same processed BLAST hits, the same MySQL-derived exon
masks, the same query FASTA that the BLAST run used, and the same `tfasty35` binary. Only
the `pgenes` stage (`runScripts.py`) was re-run, so BLAST itself is not a variable.
`processBlastOutput.py` was compared separately on the same raw BLAST output.

`tfasty35` seeds its shuffled-library statistics from the wall clock — `comp_lib2.c` calls
`irand(0)`, and `irand` in `nrandom.c` does `n = time(NULL); srandom(n)`. Two runs in the
same second therefore agree, and runs in different seconds may not. To remove this as a
variable, each job was run under an `LD_PRELOAD` shim that overrides `time()` with a fixed
value. Neither `tfasty35` nor the pipeline was modified, and the shipped pipeline seeds
from the clock exactly as the original does; the shim exists only for testing.

The full matrix was 3 arms × 2 seeds (7000 and 1000) × 24 chromosomes (1–22, X, Y) ×
2 strands = **288 jobs, all completing cleanly**.

## Results

### The benchmark reproduces legacy PseudoPipe exactly

| Comparison | Seed 7000 | Seed 1000 |
|---|---|---|
| final table, whole lines | **identical** (0 calls unique to either side) | **identical** |
| per-chromosome filter stage and final GFF, byte for byte | **96 / 96 files identical** | **96 / 96 identical** |

Both arms produce 17,734 calls. There is no difference anywhere, at either seed.

### The Python 3 port differs in three lines, all ties

| Comparison | Seed 7000 | Seed 1000 |
|---|---|---|
| final table | 3 lines unique to each side | 3 lines unique to each side (the same ones) |
| per-chromosome files, byte for byte | 93 / 96 identical | 93 / 96 identical |

The three differences are the same at both seeds:

1. **Two parent relabels.** The call is identical in coordinates, strand, score and
   classification, but names a different parent protein — one whose amino-acid sequence is
   **byte-identical** to the other's. **108,770 of 245,535 queries (44%)** share a sequence
   with at least one other query, so which one is reported is arbitrary.

2. **chr19:17781452.** Three queries — `ENSP00000514195.1`, `ENSP00000514198.1`,
   `ENSP00000514212.1` — have identical 797-residue sequences and hit the same locus. v1
   lets 514198 win the 3-exon call at 17781230–17781818 (DUP) and emits the remaining exon
   17781452–17781541 as a separate FRAG; v2 lets 514195 win and absorbs that exon into the
   DUP. Same locus, same underlying alignments, different tie winner.

3. **chr9:62833410.** `removeOverlapSameQuery` discards a match when another match of the
   same query contains it. Here two matches of `ENSP00000500024.1` each contain the other,
   as the run logs show:

   ```
   v1:  ... ENSP00000500024.1===9===62833834 contains ENSP00000500024.1===9===62833455, ignored ...
   v2:  ... ENSP00000500024.1===9===62833455 contains ENSP00000500024.1===9===62833834, ignored ...
   ```

   With mutual containment the survivor is decided by input order. v2's survivor produces a
   FRAG at 62833410–62833685; v1's does not. Both arms keep the neighbouring PSSD call at
   62837244–62837962 identically.

The three byte-differing files are `9.sptrembl.all.gff` (1 line), `19.sptrembl.all.gff`
(5 lines) and `Y.sptrembl.all.gff` (2 lines). The chrY case does not reach the final table
at all: the call is identical in every reported field and differs only in the internal match
identifier and representative hit start (columns 9–10), another same-query tie.

### The seed affects all three arms identically

Comparing each arm against itself across the two seeds, every arm differs in exactly one
call, and it is the same call in all three:

```
14  18709475  18711983  -  ENSP00000462408.2  ...  FRAG   (seed 7000)
14  18709475  18712643  -  ENSP00000462408.2  ...  DUP    (seed 1000)
```

For this record the two frames' statistics are close enough that the seed decides which is
listed first, flipping the call between DUP and FRAG. That legacy PseudoPipe, the benchmark
and the Python 3 port all flip together, in the same direction, at the same seed, shows the
behaviour belongs to `tfasty35` and not to any of the three implementations. This locus is
also why an earlier unpinned comparison showed a fourth difference between v2 and v1: with
the seed fixed, it disappears.

### Supporting comparisons

| Check | Result |
|---|---|
| `v1` run twice with the clock seed, no pinning | **identical** — 17,734 calls, 0 differences |
| `v2` vs `v2` before the 2026-09 review fixes | **identical** — the fixes changed no output |
| `processBlastOutput.py`, v2 vs the original run | 96 files, **0 content differences** (19 differ only in the order of tied lines) |

## Known non-determinism

PseudoPipe contains several points where equally-scoring candidates must be ordered, and
the tie-break is not specified by the algorithm:

- **`tfasty35`'s clock-seeded shuffle** — affects borderline DUP/FRAG calls, identically in
  every version;
- **identical query sequences** — 44% of queries have a sequence-identical twin, so the
  reported parent among such a set is arbitrary;
- **equal-extent hits** of the same query, where containment holds in both directions;
- **`sort` tie order**, which depends on locale: 19 of 96 processed-hit files differ between
  runs only in the order of tied lines.

These were left as they are, so that v2 matches v1's behaviour rather than diverging from it
in the name of reproducibility. The measured magnitude is **3 calls in 17,734 (0.017%)**
between v1 and v2.

Consequently, two runs of PseudoPipe — of any version, on any machine — may differ in a
handful of borderline calls. Analyses should not depend on a single borderline call being
reproduced exactly.

## Reproducing

The runs and comparison scripts live outside the repository:

- `gff_test/seedfull_2026-09-30/` — the 288-job genome-wide fixed-seed matrix above;
  `jobs.txt`, `compare.py`, `result.log`, and `fixtime.c` (the `time()` shim).
- `gff_test/regress_2026-09-17/` — the earlier three-arm regression, `result.log`.
- `gff_test/v1v2_full/result_rerun.log` — the v1-run-twice stability control.

Final tables are built with `PseudoPipe2.0/ext/genPgeneResult.sh` and compared as whole
lines, order-independently; intermediate files are compared byte for byte.
