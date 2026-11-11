# Validation: does the Python 3 port reproduce legacy PseudoPipe?

This document records the evidence that `PseudoPipe2.0` (Python 3) produces the same
pseudogene calls as the original Python 2 pipeline, and characterises the small number of
calls that differ and why.

**Summary.** On a genome-wide GRCh38 run of 17,475 pseudogene calls, with the alignment
program's random seed held fixed so that it is not a variable:

- the Python 2 benchmark reproduces `PseudoPipe1.0` **exactly** — every call, and every
  intermediate file byte for byte, on all 24 chromosomes and both strands, at two
  independent seeds;
- the Python 3 port agrees with the Python 2 pipeline on **17,469 of 17,475 calls
  (99.966%)**;
- all six differing lines are ties between indistinguishable candidates, not differences
  in algorithm.

All three arms run the `overlapMask` exon-mask filter, which is what all four versions
ship. An earlier run of this matrix used the superseded `locateMatch` filter; see
[the filter section](#the-exon-mask-filter) for why it was replaced and what changed.

## Design

Three arms were run from identical inputs, so that any difference is attributable to the
code and not to the data:

| Arm | Code | Language | Filter |
|---|---|---|---|
| `v1` | `PseudoPipe1.0` | Python 2 | `overlapMask` |
| `bench` | `PseudoPipe_benchmark` — v1 logic, print statements translated | Python 2 | `overlapMask` |
| `v2` | `PseudoPipe2.0` | Python 3 | `overlapMask` |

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

### The benchmark reproduces PseudoPipe1.0 exactly

| Comparison | Seed 7000 | Seed 1000 |
|---|---|---|
| final table, whole lines | **identical** (0 calls unique to either side) | **identical** |
| per-chromosome filter stage and final GFF, byte for byte | **96 / 96 files identical** | **96 / 96 identical** |

Both arms produce 17,475 calls. There is no difference anywhere, at either seed.

### The Python 3 port differs in six lines, all ties

| Comparison | Seed 7000 | Seed 1000 |
|---|---|---|
| final table | 6 lines unique to each side | 6 lines unique to each side (the same ones) |
| per-chromosome files, byte for byte | 90 / 96 identical | 90 / 96 identical |

**Five are parent relabels.** The call is identical in coordinates, strand, score and
classification, but names a different parent protein — one whose amino-acid sequence is
**byte-identical** to the other's. **108,770 of 245,535 queries (44%)** share a sequence
with at least one other query, so which one is reported is arbitrary.

| Locus | v1 reports | v2 reports |
|---|---|---|
| chr1:15943427-15943924 − FRAG | `ENSP00000639532.1` | `ENSP00000478557.1` |
| chr6:29672809-29673582 − FRAG | `ENSP00000618681.1` | `ENSP00000379464.4` |
| chr19:11721926-11722477 − FRAG | `ENSP00000582243.1` | `ENSP00000339585.4` |
| chr19:11722523-11722750 − FRAG | `ENSP00000634039.1` | `ENSP00000292176.2` |
| chr19:17781230-17781818 + DUP | `ENSP00000514198.1` | `ENSP00000514195.1` |

**The sixth is one unpaired call on each side**, and both are the same two loci the
superseded run found:

1. **chr19:17781452** — the same locus as the DUP relabel above. Three queries,
   `ENSP00000514195.1`, `ENSP00000514198.1` and `ENSP00000514212.1`, have identical
   797-residue sequences and hit it. v1 lets 514198 win the 3-exon DUP at
   17781230–17781818 and emits the remaining exon 17781452–17781541 as a separate FRAG;
   v2 lets 514195 win and absorbs that exon into the DUP. Same locus, same underlying
   alignments, different tie winner — so this one phenomenon accounts for two of the six
   lines.

2. **chr9:62833410.** `removeOverlapSameQuery` discards a match when another match of the
   same query contains it. Here two matches of `ENSP00000500024.1` each contain the other,
   as the run logs show:

   ```
   v1:  ... ENSP00000500024.1===9===62833834 contains ENSP00000500024.1===9===62833455, ignored ...
   v2:  ... ENSP00000500024.1===9===62833455 contains ENSP00000500024.1===9===62833834, ignored ...
   ```

   With mutual containment the survivor is decided by input order. v2's survivor produces a
   FRAG at 62833410–62833685; v1's does not. Both arms keep the neighbouring PSSD call at
   62837244–62837962 identically.

The six byte-differing files are `1.sptrembl.all.gff`, `6.sptrembl.all.gff`,
`9.sptrembl.all.gff`, `19.sptrembl.all.gff` and `Y.sptrembl.all.gff` on the minus strand
and `19.sptrembl.all.gff` on the plus strand. The chrY case does not reach the final table
at all: the call at 20357617–20358506 is identical in every reported field and differs only
in the internal match identifier and representative hit start (columns 9–10), another
same-query tie.

### The seed affects all three arms identically

Comparing each arm against itself across the two seeds, every arm differs in exactly one
call, and it is the same call in all three:

```
14  18709475  18711983  -  ENSP00000462408.2  ...  FRAG   (seed 7000)
14  18709475  18712643  -  ENSP00000462408.2  ...  DUP    (seed 1000)
```

For this record the two frames' statistics are close enough that the seed decides which is
listed first, flipping the call between DUP and FRAG. That `PseudoPipe1.0`, the benchmark
and the Python 3 port all flip together, in the same direction, at the same seed, shows the
behaviour belongs to `tfasty35` and not to any of the three implementations.

## The exon-mask filter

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
this validation uses (80% / 70% in the CHM13 masks). When an exon is nested inside a larger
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

Independent corroboration: the lab's upstream working tree retains
`locateMatch` as `core/filterEnsemblGene.old.py` and carries `overlapMask` under the live
filename, i.e. the authors retired it. `PseudoPipe2.0` originally shipped a faithful Python 3
translation of `overlapMask`; commit `888aca0` replaced it with `locateMatch` in v2 and conda,
and that is the change now reverted.

### What the filter change did to this validation

The matrix was run twice, once per filter, with everything else held constant:

| | `locateMatch` (superseded) | `overlapMask` (shipped) |
|---|---|---|
| calls, every arm and seed | 17,734 | **17,475** (−259, −1.46%) |
| `bench` vs `v1` | identical, 96/96 byte-identical | **identical, 96/96 byte-identical** |
| `v2` vs `v1`, final table | 3 lines each side | **6 lines each side** |
| of which parent relabels | 2 | **5** |
| of which unpaired calls | 1 | **1** (same two loci) |
| `v2` vs `v1`, byte-identical files | 93/96 | **90/96** |
| agreement | 99.983% | **99.966%** |
| seed flips one call in all three arms | yes, same call | **yes, same call** |

The conclusion is unchanged: the Python 2 benchmark reproduces `PseudoPipe1.0` exactly, and
every Python 3 difference is a tie the algorithm does not specify. The count of such ties
rose from 3 to 6 because three further loci became sequence-identical-parent relabels once
the correct filter was applied; none is a behavioural difference between the two languages.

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

None of these involves the exon-mask filter. They were left as they are, so that v2 matches
v1's behaviour rather than diverging from it in the name of reproducibility. The measured
magnitude is **6 calls in 17,475 (0.034%)** between v1 and v2.

Consequently, two runs of PseudoPipe — of any version, on any machine — may differ in a
handful of borderline calls. Analyses should not depend on a single borderline call being
reproduced exactly.

## Reproducing

The runs and comparison scripts live outside the repository:

- `gff_test/seedfull_overlapmask_2026-11-11/` — the 288-job genome-wide fixed-seed matrix
  reported above, under the shipped `overlapMask` filter; `jobs.txt`, `compare.py`,
  `result.log`, and `fixtime.c` (the `time()` shim).
- `gff_test/seedfull_2026-09-30/` — the same matrix under the superseded `locateMatch`
  filter, retained for the comparison in the table above.
- `gff_test/regress_2026-09-17/` — the earlier three-arm regression, `result.log`.
- `gff_test/v1v2_full/result_rerun.log` — the v1-run-twice stability control.

Final tables are built with `PseudoPipe2.0/ext/genPgeneResult.sh` and compared as whole
lines, order-independently; intermediate files are compared byte for byte.
