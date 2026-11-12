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

### anaconda.org, not anaconda.com

These are two different services and the distinction is easy to miss.

* **anaconda.org** hosts classic conda channels -- the `conda install -c <name>`
  form. This is what we publish to.
* **anaconda.com** is the newer unified platform. An organisation created there
  is *not* a conda channel, and `anaconda upload` cannot target it: every site
  in the client's config points at `https://api.anaconda.org`.

Logging in at anaconda.com and then uploading fails with a message that reads
like a permissions problem but is not:

```
Using Anaconda API: https://api.anaconda.org
[ERROR] User "gersteinlab" does not exist
```

The namespace simply does not exist on the service the uploader talks to.
Create the organisation at <https://anaconda.org> (separate registration from
anaconda.com; the same email is fine) before going further.

```bash
conda install -n base -c conda-forge conda-build anaconda-client
anaconda login          # at the destination prompt, choose anaconda.org
anaconda whoami         # confirm: api.anaconda.org, and your user
```

`--user gersteinlab` below is correct as written: you authenticate as yourself
and `--user` names the destination organisation, which your account must have
upload rights to. Substituting your personal username publishes to your own
channel instead of the lab's.

## 1. Build and upload `fasta35`

It is architecture-specific, so build it once per platform you want to support
(at minimum `linux-64`; add `osx-64` / `osx-arm64` on a Mac).

```bash
cd PseudoPipe_conda_v2.1
conda build recipe-fasta35/ --override-channels -c conda-forge \
    --output-folder build-out
anaconda upload --user gersteinlab build-out/linux-64/fasta35-35.1.5-*.conda
```

`--override-channels` matters here. If the base config also carries `defaults`,
the solve can run for over an hour; pinned to conda-forge alone it takes minutes.

## 2. Build and upload `pseudopipe`

`pseudopipe` depends on `fasta35`, so either upload it first (above) or pass
`--use-local` so the solver can see your freshly-built copy.

```bash
conda build recipe/ --override-channels \
    -c file://$PWD/build-out -c conda-forge -c bioconda \
    --output-folder build-out
anaconda upload --user gersteinlab build-out/noarch/pseudopipe-2.1-*.conda
```

`-c file://$PWD/build-out` points at the `fasta35` you just built. Once it is
published, `-c gersteinlab` can be used instead.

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
conda create -n pp-test --override-channels --strict-channel-priority \
    -c gersteinlab -c conda-forge -c bioconda pseudopipe
conda activate pp-test

which ppipe processEnsemblFiles genPgeneResult
tblastn -version
tfasty35 -h 2>&1 | head -2

source $CONDA_PREFIX/share/pseudopipe/bin/env.sh /tmp/in /tmp/out
echo "$blastExec"      # -> $CONDA_PREFIX/bin/tblastn
echo "$fastaExec"      # -> $CONDA_PREFIX/bin/tfasty35
```

---

## Verified locally (2026-11-12)

Both recipes were built and installed end to end before this document was
written, on linux-64 with conda-build 26.9.1:

| | result |
|---|---|
| `fasta35-35.1.5-h9bf148f_0.conda` | builds, test block passes |
| `pseudopipe-2.1-0.conda` | builds noarch, 17 entry points, test block passes |
| clean `conda create` | resolves pseudopipe + fasta35 + blast 2.16.0 + bedtools 2.31.1 |
| `env.sh` in that environment | resolves `blastExec`, `makeblastdb`, `fastaExec` into `$CONDA_PREFIX/bin` |

Three faults were found this way and fixed, none of them visible to a YAML or
shell syntax check: `build.sh` declared alongside a `build: script:` key, which
conda-build rejects outright; and two compile failures in FASTA 35.1.5 under a
current toolchain -- an implicit `getopt` declaration, and C23 reinterpreting
K&R empty parameter lists as `(void)`. The latter two are handled by pinning
`-std=gnu17` in `recipe-fasta35/build.sh` rather than patching upstream sources.

What has **not** been verified is the upload itself, which needs credentials for
the organisation.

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
