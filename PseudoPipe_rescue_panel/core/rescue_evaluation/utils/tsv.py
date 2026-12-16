"""TSV conventions of the chain.

read_tsv        skips leading '# ' comment lines (the `# cmd:` / `# OD-18 ...` provenance lines), csv.DictReader
read_tsv_any    skips every line starting with '#' (the convention of the CALL step's inputs)
read_tsv_crlf   read_tsv with '\\r' stripped from the values (tables written with CRLF), [] when the file is absent
write_tsv       optional '# comment' first line, LF line ends, atomic (.tmp then os.replace)        -- every rescue-folder table
write_tsv_crlf  csv.DictWriter defaults (CRLF line ends), no comment, not atomic                   -- structure/calls.tsv (the CALL table)
fnum            float(x) or a default
"""
import csv
import os


def read_tsv(path):
    with open(path) as fh:
        lines = [ln for ln in fh if not ln.startswith("# ")]
    return list(csv.DictReader(lines, delimiter="\t"))


def read_tsv_any(path):
    with open(path) as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def read_tsv_crlf(path):
    if not os.path.exists(path):
        return []
    return [{k: (v.rstrip("\r") if isinstance(v, str) else v) for k, v in r.items()} for r in read_tsv(path)]


def write_tsv(path, rows, cols, comment=None):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as fh:
        if comment:
            fh.write(f"# {comment}\n")
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)
    return path


def write_tsv_crlf(path, rows, cols=None):
    cols = cols or list(rows[0])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    return path


def fnum(x, default=1e9):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default
