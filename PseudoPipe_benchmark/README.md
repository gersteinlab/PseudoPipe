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
verification and for reproducing historical results.

## Relationship to PseudoPipe1.0

The `core/` scripts here are byte-identical to `PseudoPipe1.0/core/` except for
`processBlastOutput.py`, which differs in two ways, neither affecting behaviour:

- its shebang is `#!/usr/bin/env python2` rather than `#!/usr/bin/env python`,
  so it runs under Python 2 on systems where `python` is Python 3
- one `print` statement is parenthesised

`core/` also carries two extra exon extractors, `extractKPExonLocations-Aug2016.py`
(the one `bin/env.sh` selects) and `extractKPExonLocations-Jan2016.py`.

## Validation

[docs/VALIDATION.md](../docs/VALIDATION.md) records the evidence that the Python 3
port reproduces legacy PseudoPipe: this Python 2 benchmark is identical to
PseudoPipe1.0 genome-wide and byte for byte, and PseudoPipe2.0 agrees on 17,731
of 17,734 calls, the three exceptions being ties between candidates the
algorithm cannot distinguish.

One caveat that document explains in full and that matters whenever you compare
two runs: `tfasty35` seeds its shuffled-library statistics from the wall clock,
so a borderline call can land differently between runs of the *same* code. Two
runs in the same second agree; runs in different seconds need not. The
genome-wide comparisons pin the seed for exactly this reason.

## Requirements

- Unix-like OS (bash)
- **Python 2** -- this tree is Python 2 code and will not run under Python 3
- BLAST 2.2.13 and FASTA 35.1.5, both bundled under `dependencies/`

`bin/env.sh` resolves all three tools inside this tree via `PSEUDOPIPE_HOME`, so
no paths need editing:

```sh
export formatDB=$PSEUDOPIPE_HOME/dependencies/blast-2.2.13/bin/formatdb
export blastExec=$PSEUDOPIPE_HOME/dependencies/blast-2.2.13/bin/blastall
export fastaExec=$PSEUDOPIPE_HOME/dependencies/fasta-35.1.5/tfasty35
export pythonExec=python2
```

If `python2` is not on your `PATH`, point `pythonExec` at your interpreter, or
put a `python2` shim ahead of it.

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

- source `bin/env.sh` from this tree, which already points at the bundled
  BLAST and FASTA rather than paths you must fill in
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
