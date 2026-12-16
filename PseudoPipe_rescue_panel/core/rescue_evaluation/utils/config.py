"""rescue.config loader.  rescue.config SOURCES scope.config; every path and knob of the chain comes from `C = load()`.

Asserts on every load: RESCUE_CHROMOSOMES is a subset of scope CHROMOSOMES, and no absolute RESCUE_* value resolves into a
FORBIDDEN run root (values holding a `{` are patterns and are exempt).  RESCUE_CONFIG names the file; without it the file is
<rescue folder>/rescue.config relative to the scripts directory that holds this package."""
import os
import re
import sys

from .seq import bare

_REF = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)\}")
_SRC = re.compile(r"^\s*source\s+(\S+)\s*$")
LANE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))      # <rescue folder>/scripts/utils -> <rescue folder>
CONFIG = os.environ.get("RESCUE_CONFIG", os.path.join(LANE, "rescue.config"))


class Cfg(dict):
    def chromosomes(self):
        return self["RESCUE_CHROMOSOMES"].split()

    def scope_chromosomes(self):
        return self["CHROMOSOMES"].split()

    def pairs(self, key):
        """'C0035263:CHIAP3 C009...:X' -> [(cand_id, name)]"""
        return [tuple(t.split(":", 1)) for t in self[key].split()]

    def f(self, key):
        return float(self[key])

    def i(self, key):
        return int(self[key])

    def forecast(self, tier, chrom):
        return int(self[f"RESCUE_FORECAST_TIER{tier}_chr{chrom}"])

    def genome_fa(self, chrom):
        return self["GENOME_CHR_FA_PATTERN"].format(chrom=bare(chrom))

    def mmseqs_hits(self, chrom):
        return self["MMSEQS_HITS_PATTERN"].format(chrom=bare(chrom))


def _parse(path, kv):
    with open(path) as fh:
        for ln in fh:
            s = ln.strip()
            m = _SRC.match(s)
            if m:
                _parse(os.path.expandvars(m.group(1)), kv)
                kv.setdefault("_SOURCED", []).append(m.group(1))
                continue
            if not s or s.startswith("#") or "=" not in s:
                continue
            k, v = s.split("=", 1)
            k, v = k.strip(), v.strip()
            if len(v) >= 2 and v[0] == v[-1] and v[0] in "\"'":
                v = v[1:-1]
            kv[k] = _REF.sub(lambda mm: kv.get(mm.group(1), os.environ.get(mm.group(1), "")), v)
    return kv


def load(path=None):
    kv = _parse(path or CONFIG, Cfg())
    src = kv.get("_SOURCED", [])
    assert src and src[0].endswith("scope.config"), "rescue.config must SOURCE a scope.config (<rescue folder>/scope.config)"
    scope = set(kv["CHROMOSOMES"].split())
    mine = kv["RESCUE_CHROMOSOMES"].split()
    assert mine, "RESCUE_CHROMOSOMES is empty"
    bad = [c for c in mine if c not in scope]
    if bad:
        raise SystemExit(f"[rescue] RESCUE_CHROMOSOMES {bad} not a subset of scope.config CHROMOSOMES {sorted(scope)}")
    forb = [os.path.realpath(p) for p in kv.get("FORBIDDEN_RUN_ROOTS", "").split()]
    for k, v in kv.items():
        if isinstance(v, str) and v.startswith("/") and "{" not in v:
            rp = os.path.realpath(v)
            for f in forb:
                if k != "FORBIDDEN_RUN_ROOTS" and (rp == f or rp.startswith(f + os.sep)):
                    raise SystemExit(f"[rescue] FORBIDDEN input {k}={v}")
    return kv


def assert_allowed(C, path):
    rp = os.path.realpath(path)
    for f in C.get("FORBIDDEN_RUN_ROOTS", "").split():
        f = os.path.realpath(f)
        if rp == f or rp.startswith(f + os.sep):
            raise SystemExit(f"[rescue] FORBIDDEN input: {path}")
    return path


def check(C):
    """The `--check` report: every absolute RESCUE_* path must exist (multi-path values are space-separated). Returns the exit code."""
    bad = 0
    for k, v in C.items():
        if k.startswith("RESCUE_") and isinstance(v, str) and v.startswith("/") and k not in ("RESCUE_RESULTS", "RESCUE_LOGS"):
            ok = all(os.path.exists(p) for p in v.split())
            bad += (not ok)
            print(f"  [{'ok' if ok else 'MISSING'}] {k}: {v}")
    print(f"[rescue] RESCUE_CHROMOSOMES={C['RESCUE_CHROMOSOMES']} subset of CHROMOSOMES={C['CHROMOSOMES']}: ok")
    print(f"[rescue] {'OK' if not bad else str(bad) + ' PROBLEM(S)'}")
    return 1 if bad else 0


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="rescue.config: --check every RESCUE_* path, or --get KEY")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--get")
    a = ap.parse_args(argv)
    C = load()
    if a.get:
        print(C[a.get])
        return 0
    return check(C)


if __name__ == "__main__":
    sys.exit(main())
