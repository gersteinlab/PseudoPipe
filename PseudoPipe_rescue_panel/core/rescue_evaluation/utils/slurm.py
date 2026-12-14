"""SLURM accounting helpers for the reports (sacct must be on PATH)."""
import collections
import re
import subprocess

JOBKEY_RE = re.compile(r"(SELECT_ARRAY|FILTER|MSA|FOLD_ARRAY|FOLDSEEK|CALL)=(\d+)")      # the keys of logs/_jobids.txt lines


def sacct(ids):
    """{jobid: dict(name state elapsed submit start end ncpus partition)} for the given job ids (allocations only)."""
    if not ids:
        return {}
    out = subprocess.run(["sacct", "-j", ",".join(ids), "-X", "-n", "-P",
                          "--format=JobID,JobName,State,Elapsed,Submit,Start,End,NCPUS,Partition"],
                         capture_output=True, text=True).stdout
    rows = {}
    for ln in out.splitlines():
        f = ln.split("|")
        if len(f) >= 9:
            rows[f[0]] = dict(name=f[1], state=f[2], elapsed=f[3], submit=f[4], start=f[5], end=f[6], ncpus=f[7], partition=f[8])
    return rows


def sacct_tasks(array_id):
    """[(jobid, elapsed, start, end, state)] of one job array, task rows included."""
    out = subprocess.run(["sacct", "-j", array_id, "-n", "-P", "--format=JobID,Elapsed,Start,End,State"],
                         capture_output=True, text=True).stdout
    return [ln.split("|") for ln in out.splitlines() if ln.count("|") >= 4]


def hms(sec):
    sec = int(sec)
    return f"{sec // 3600}h{(sec % 3600) // 60:02d}m"


def el2s(e):
    """SLURM Elapsed ('[D-]HH:MM:SS') -> seconds."""
    d, _, t = e.rpartition("-")
    h, m, s = (int(x) for x in t.split(":"))
    return (int(d) * 86400 if d else 0) + h * 3600 + m * 60 + s


def jobs_for(lane, chrom):
    """job ids per step for one chromosome from logs/_jobids.txt."""
    J = collections.defaultdict(list)
    for ln in open(f"{lane}/logs/_jobids.txt"):
        if not ln.startswith(f"chr{chrom} "):
            continue
        for k, v in JOBKEY_RE.findall(ln):
            J[k].append(v)
    return J
