# PseudoPipe benchmark

## Introduction

This tree exists to answer one question: did translating PseudoPipe from Python 2
to Python 3 change any of its results?

It runs legacy PseudoPipe's algorithm under Python 2, with the same BLAST and
FASTA versions the original used, so that its output can be compared against
both [PseudoPipe1.0](../PseudoPipe1.0) (the original release) and
[PseudoPipe2.0](../PseudoPipe2.0) (the Python 3 port) on identical inputs. Any
difference between this tree and PseudoPipe2.0 is attributable to the
translation; any difference between this tree and PseudoPipe1.0 would mean this
tree is not a faithful copy.

**Use PseudoPipe2.0 or PseudoPipe_conda_v2.1 for real work.** This tree is for
verifying the Python 2 to Python 3 translation. It is not a bit-for-bit reproduction
of the historical release -- see [the exon-mask filter](#the-exon-mask-filter) below
for why, and for how to reproduce pre-2026 results.

## Relationship to PseudoPipe1.0

Both trees run the same algorithm under Python 2. `core/` differs from
`PseudoPipe1.0/core/` only in ways that do not affect behaviour:

- every `core/` script carries `#!/usr/bin/env python2` rather than
  `#!/usr/bin/env python`. `runScripts.py` execs each stage directly, so the
  shebang decides the interpreter; on any current system `python` is Python 3
  and this Python 2 code would fail immediately. Only the shebang line differs.
  `processBlastOutput.py` additionally has one `print` statement parenthesised
- `filterEnsemblGene.py` — same `overlapMask` implementation, with leading tabs
  expanded to spaces so the file passes `python2 -tt`. Verified behaviour-preserving:
  identical token stream (669 tokens) and byte-identical output on the same input

`core/` also carries `extractKPExonLocations-Jan2016.py` alongside the
`-Aug2016.py` that `bin/env.sh` selects.

### The exon-mask filter

Both trees ship `overlapMask`, and `filterEnsemblGene.old.py` preserves the
superseded `locateMatch` for provenance and for reproducing pre-2026 results.

This matters for what this tree is for. `locateMatch` is the implementation the
historical releases shipped, but it is **wrong on the mask files PseudoPipe
actually produces**: it assumes the exon intervals are disjoint, and with one row
per Ensembl `exon_id` they are not. It therefore keeps BLAST hits that sit on
protein-coding exons — 96,787 of them genome-wide, 2.51% of its own output,
measured against a brute-force reference that `overlapMask` matches exactly.
[docs/VALIDATION.md](../docs/VALIDATION.md) has the adjudication.

So this tree deliberately does **not** reproduce the historical release
bit-for-bit. Its job is to isolate the Python 2 → Python 3 translation, which
requires running the same filter as the arms it is compared against; a tree that
pinned `locateMatch` while PseudoPipe1.0 and 2.0 ship `overlapMask` would confound
the translation with an algorithm change. To reproduce a pre-2026 result, point
`runScripts.py`'s first stage at `filterEnsemblGene.old.py`.

## Validation

[docs/VALIDATION.md](../docs/VALIDATION.md) records the evidence, re-run under the
shipped `overlapMask` filter: this Python 2 benchmark is identical to PseudoPipe1.0
genome-wide and byte for byte at both seeds, and PseudoPipe2.0 agrees on 17,469 of
17,475 calls (99.966%). All six exceptions are ties between candidates the algorithm
cannot distinguish -- five parent relabels where the two parents have byte-identical
sequences, and one locus where mutual containment makes the survivor depend on input
order.

That document also compares the run against the same matrix under the superseded
`locateMatch` filter, so the effect of the filter change on the validation itself is
on the record.

One caveat that document explains in full and that matters whenever you compare
two runs: `tfasty35` seeds its shuffled-library statistics from the wall clock,
so a borderline call can land differently between runs of the *same* code. Two
runs in the same second agree; runs in different seconds need not. The
genome-wide comparisons pin the seed for exactly this reason.

## Requirements

- Unix-like OS (bash)
- **Python 2** -- this tree is Python 2 code and will not run under Python 3
- **BLAST 2.2.13** (`formatdb`, `blastall`) and **FASTA 35.1.5** (`tfasty35`)

The exact versions matter: this tree exists to reproduce the legacy release, and
newer BLAST or a newer FASTA series would change the results it is meant to pin.
Neither is bundled -- binaries are not tracked in the repository.

| Tool | Where to get it |
|---|---|
| BLAST 2.2.13 | NCBI's legacy archive, <https://ftp.ncbi.nlm.nih.gov/blast/executables/legacy.NOTSUPPORTED/2.2.13/> (`blast-2.2.13-x64-linux.tar.gz`) |
| FASTA 35.1.5 | <https://fasta.bioch.virginia.edu/wrpearson/fasta/fasta33-35/fasta-35.1.5.tar.gz>; build `tfasty35` with `make -f Makefile.linux tfasty35` |

Note that FASTA 35 is 2007-era C: on a current compiler it needs
`-std=gnu17 -Wno-implicit-function-declaration -Wno-implicit-int`, otherwise
K&R-style declarations fail under C23. `PseudoPipe_conda_v2.1/recipe-fasta35/`
packages exactly this build if you would rather let conda do it.

`bin/env.sh` finds the three tools either way: it prefers a `dependencies/` tree
placed beside this directory (laid out as `dependencies/blast-2.2.13/bin/` and
`dependencies/fasta-35.1.5/`), and otherwise takes them from `PATH`.

The scripts find their interpreter through `#!/usr/bin/env python2`, so a
`python2` on `PATH` is all that is needed -- no shim is required. If your
interpreter is named something else, point `pythonExec` at it in `bin/env.sh`.

## Annotation input

This tree takes the **six Ensembl MySQL dump tables** only, as legacy PseudoPipe
did. The single-GTF/GFF3 route exists in PseudoPipe2.0 and
PseudoPipe_conda_v2.1, not here -- adding it would make this tree diverge from
the release it exists to reproduce.

## Running it

The steps match legacy PseudoPipe's protocol, kept here as
[README/ppipe_protocol.html](README/ppipe_protocol.html) and also reproduced in
[PseudoPipe1.0/README.md](../PseudoPipe1.0/README.md). Follow those, with two
differences:

- source `bin/env.sh` from this tree, which resolves BLAST and FASTA for you
  rather than leaving paths to fill in
- invoke the pipeline with `python2`

To compare against another tree, run both from the *same* processed BLAST hits,
the same exon masks, the same peptide FASTA and the same `tfasty35` binary, and
re-run only the `pgenes` stage (`core/runScripts.py`) so that BLAST itself is not
a variable. Build the final tables with `ext/genPgeneResult.sh` and compare them
as whole lines, order-independently. `docs/VALIDATION.md` describes this setup,
including how the seed is pinned.

## References

To cite PseudoPipe, please refer to the following publication:
[DOI 10.1093/bioinformatics/btl116](https://doi.org/10.1093/bioinformatics/btl116)

> **Citation**  
> Zhang Z, Carriero N, Zheng D, Karro J, Harrison PM, Gerstein M. *PseudoPipe: an automated pseudogene identification pipeline*. Bioinformatics. 2006 Jun 15;22(12):1437-9.

For more information visit http://www.pseudogene.org/pseudopipe/ and https://www.gersteinlab.org/
