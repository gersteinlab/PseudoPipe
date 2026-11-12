# Publishing PseudoPipe to the `gersteinlab` conda channel

This makes PseudoPipe installable with a single command:

```bash
conda install -c gersteinlab -c conda-forge -c bioconda pseudopipe
```

Two packages are published, because PseudoPipe needs **tfasty35** and no public
channel provides it — bioconda's `fasta3` is the 36.x series, a different
aligner version:

| Package | Recipe | Arch | Source |
|---|---|---|---|
| `fasta35` | `recipe-fasta35/` | per-platform | upstream `fasta-35.1.5.tar.gz`, sha256-pinned |
| `pseudopipe` | `recipe/` | `noarch` | this repository |

`blast 2.16.*` and `bedtools` come from bioconda; `numpy` and `matplotlib-base`
from conda-forge. Nothing has to be compiled by the user.

---

## One-time setup

```bash
conda install -n base -c conda-forge conda-build anaconda-client
anaconda login          # use an account with write access to the gersteinlab org
```

## 1. Build and upload `fasta35`

It is architecture-specific, so build it once per platform you want to support
(at minimum `linux-64`; add `osx-64` / `osx-arm64` on a Mac).

```bash
cd PseudoPipe_conda_v2.1
conda build recipe-fasta35/ -c conda-forge --output-folder build-out
anaconda upload --user gersteinlab build-out/*/fasta35-35.1.5-*.conda
```

## 2. Build and upload `pseudopipe`

`pseudopipe` depends on `fasta35`, so either upload it first (above) or pass
`--use-local` so the solver can see your freshly-built copy.

```bash
conda build recipe/ -c gersteinlab -c conda-forge -c bioconda --output-folder build-out
anaconda upload --user gersteinlab build-out/noarch/pseudopipe-2.1-*.conda
```

`noarch: generic` means this one build serves every platform.

## 3. Make the channel public

New organisation channels are private by default — a private channel will fail
for anyone outside the org with a 401, which looks like "package not found".

On <https://anaconda.org/gersteinlab>, open each package's **Settings** and set
visibility to public (or set the org default under the organisation's settings).

## 4. Verify as a user would

Test in a clean environment, from outside the org account, so you are exercising
the real install path and not your local build cache:

```bash
conda create -n pp-test -c gersteinlab -c conda-forge -c bioconda pseudopipe
conda activate pp-test

which ppipe processEnsemblFiles genPgeneResult
tblastn -version
tfasty35 -h 2>&1 | head -2

source $CONDA_PREFIX/share/pseudopipe/bin/env.sh /tmp/in /tmp/out
echo "$blastExec"      # -> $CONDA_PREFIX/bin/tblastn
echo "$fastaExec"      # -> $CONDA_PREFIX/bin/tfasty35
```

---

## Where things land

```
$CONDA_PREFIX/bin/ppipe, processEnsemblFiles, genPgeneResult, ...   wrappers
$CONDA_PREFIX/share/pseudopipe/{bin,core,ext}/                      the pipeline
$CONDA_PREFIX/share/pseudopipe/{README.md,GTF.md,LICENSE}           docs
```

`bin/env.sh` resolves `tblastn`, `makeblastdb` and `tfasty35` from a bundled
`dependencies/` tree when a source install provides one, and otherwise from
`PATH`. A conda install has no bundled tree, so the conda-installed tools are
used. The recipe therefore does not need to fabricate a fake `dependencies/`
directory, and nothing is written outside the package prefix at runtime.

## Releasing a new version

1. Bump `version` in `recipe/meta.yaml` (and reset `build.number` to 0).
2. Rebuild and re-upload. If only the recipe changed and not the source,
   increment `build.number` instead of `version`.
3. `fasta35` only needs rebuilding if its recipe changes — it is pinned to an
   upstream tarball that does not move.

## Why not submit to bioconda instead?

Worth doing eventually, and it would give wider reach and CI-built binaries for
every platform. Two things to settle first: bioconda would want `fasta35`
justified against the existing `fasta3` recipe, and the package currently
installs its scripts into `share/` with generated wrappers rather than being an
installable Python package, which bioconda reviewers tend to push back on. The
org channel is the right first step and does not block that later.
