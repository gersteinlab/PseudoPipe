# Validation: does the Python 3 port reproduce legacy PseudoPipe?

> ### ⚠ The run recorded below is superseded. Re-validation is in progress.
>
> Every arm of the 288-job matrix below ran the `locateMatch` exon-mask filter. That
> filter is **no longer shipped by any version**: it assumes the exon mask intervals are
> disjoint, and the mask files are not — one row per Ensembl `exon_id` means alternative
> transcripts produce heavily overlapping and nested intervals (45% overlapping, 29%
> nested in the very mask set used here). Under that input `locateMatch` inspects the
> wrong two exons and keeps hits that lie on protein-coding exons. Measured against a
> brute-force reference it wrongly retains **96,787 BLAST hits genome-wide, 2.51% of its
> own output**; `overlapMask`, which all four versions now ship, reproduces the reference
> exactly. See [the filter section](#the-exon-mask-filter-used-here-is-superseded) below.
>
> **What this means for the numbers in this document.** The comparison was *internally*
> valid — one filter across all three arms, so the py2-vs-py3 question it asked was asked
> fairly, and the conclusions about tie-breaking and seed sensitivity stand on their own.
> But the absolute call counts (17,734) and the agreement rate describe a configuration
> that is no longer published. They are retained here only until the re-run completes.
>
> Re-validation uses the same design and the same 288-job matrix with `overlapMask` in all
> three arms. This notice will be replaced by its results.

This document records the evidence that `PseudoPipe2.0` (Python 3) produces the same
pseudogene calls as the original Python 2 pipeline, and characterises the small number of
calls that differ and why.

**Summary (superseded — see the notice above).** On a genome-wide GRCh38 run of 17,734
pseudogene calls, with the alignment program's random seed held fixed so that it is not a
variable:

- the Python 2 benchmark reproduces legacy PseudoPipe **exactly** — every call, and every
  intermediate file byte for byte, on all 24 chromosomes and both strands, at two
  independent seeds;
- the Python 3 port agrees with legacy PseudoPipe on **17,731 of 17,734 calls (99.983%)**;
- the three differing lines are ties between indistinguishable candidates, not differences
  in algorithm.

## Design

Three arms were run from identical inputs, so that any difference is attributable to the
code and not to the data:

| Arm | Code | Language | Exon-mask filter as run |
|---|---|---|---|
| `v1` | `PseudoPipe1.0` | Python 2 | `locateMatch` (superseded) |
| `bench` | `PseudoPipe_benchmark` — v1 logic, print statements translated | Python 2 | `locateMatch` (superseded) |
| `v2` | `PseudoPipe2.0` | Python 3 | `locateMatch` (superseded) |

All three arms ran the same filter, which is what makes the py2-vs-py3 comparison fair;
it is simply not the filter now shipped.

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

## The exon-mask filter used here is superseded

`filterEnsemblGene.py` is the first stage of the `pgenes` run and removes BLAST hits that
overlap annotated protein-coding exons. Two implementations exist in the project's history:

| | `locateMatch` | `overlapMask` |
|---|---|---|
| Exons examined per hit | 2 — the last starting at or before `chrStart`, and at or before `chrEnd` | every exon intersecting the hit |
| Decision | an 8-case tree over `startsBetween` / `endsBetween` / index arithmetic | sum the overlap; drop at ≥ 30 nt, or if any exon is wholly contained |
| Valid when | mask intervals are **disjoint** | always |
| Now shipped by | nothing (kept as `filterEnsemblGene.old.py` for provenance) | PseudoPipe1.0, 2.0, conda, benchmark |

The masks are not disjoint. With one row per Ensembl `exon_id`, alternative transcripts
overlap: 45% of rows overlap their predecessor and 29% are nested inside it in the mask set
this validation used (80% / 70% in the CHM13 masks). When an exon is nested inside a larger
one, "the last exon starting before the hit" is not the exon containing the hit, and the
decision tree takes a branch that reports no overlap. Concretely, on chr22:

```
hit  chr22:40861752-40861985  (234 nt)
  truly inside exon 40859549-40862113  ->  234 nt of overlap
  locateMatch examines only 40860678-40860781, a 104-nt exon nested inside it;
  the hit lies past that exon's end, so the tree concludes
  "contained in one non-coding region (no overlap)" and keeps the hit.
```

Adjudicated against a brute-force reference that scans every exon for every hit:

| | chr20 M | chr21 M | chr22 M |
|---|---|---|---|
| brute-force reference | 15,709 | 19,511 | 11,165 |
| `overlapMask` | **15,709** ✓ | **19,511** ✓ | **11,165** ✓ (exact set equality) |
| `locateMatch` | 15,914 (+205) | 19,512 (+1) | 11,295 (+130) |

Genome-wide over 13,201,111 BLAST hits, `locateMatch` keeps 3,856,154 and `overlapMask`
3,759,367 — `locateMatch` wrongly retains **96,787 hits (2.51%)** and wrongly drops none.
The error concentrates in gene-dense regions, as the nesting mechanism predicts (chr19 M
−20,032; chr19 P −16,520; chr8 M −14,863). On chr22 M the wrongly-kept hits have a median
single-exon overlap of **225 nt** (min 78, max 927) — they are not borderline.

Independent corroboration: the upstream tree at `/gpfs/gibbs/pi/gerstein/PseudoPipe` retains
`locateMatch` as `core/filterEnsemblGene.old.py` and carries `overlapMask` under the live
filename, i.e. the authors retired it. `PseudoPipe2.0` originally shipped a faithful Python 3
translation of `overlapMask`; commit `888aca0` replaced it with `locateMatch` in v2 and conda,
and that is the change now reverted.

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
in the name of reproducibility. The magnitude measured in the superseded run was **3 calls in
17,734 (0.017%)** between v1 and v2; the re-run will restate it. None of the four sources of
non-determinism listed above involves the exon-mask filter, so the catalogue itself is
unaffected by the filter change.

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
