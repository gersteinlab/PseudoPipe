"""Sequences: FASTA, samtools faidx, the ColabFold jobname key, chromosome names, the Ensembl proteome."""
import collections
import hashlib
import re
import subprocess


def read_fasta(path):
    out, k = {}, None
    with open(path) as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith(">"):
                k = ln[1:].split()[0]
                out[k] = ""
            elif k is not None:
                out[k] += ln.strip()
    return out


def faidx_raw(path, region=None):
    """`samtools faidx` stdout as is (FASTA header included) -- what GeneWise is fed."""
    cmd = ["samtools", "faidx", path] + ([region] if region else [])
    return subprocess.run(cmd, capture_output=True, text=True).stdout


def faidx_seq(path, region=None):
    """`samtools faidx` with the header lines dropped: the bare sequence."""
    return "".join(l for l in faidx_raw(path, region).splitlines() if not l.startswith(">"))


def sha1_8(s):
    return hashlib.sha1(s.encode()).hexdigest()[:8]


def jobname(cand_id, ensp, pep):
    """{cand_id}__{ensp}__{sha1(peptide)[:8]} -- ColabFold resumes on the jobname alone, so the key carries the peptide."""
    return f"{cand_id}__{ensp}__{sha1_8(pep)}"


def bare(chrom):
    """'chr11' -> '11'; '11' -> '11'."""
    c = str(chrom).strip()
    return c[3:] if c.startswith("chr") else c


class Proteome:
    """Ensembl pep.all FASTA: ENSP -> sequence, gene symbol (upper case), versionless ENSG; gene -> isoforms.

    gene_key = the symbol where Ensembl gives one, else the versionless ENSG; longest = the longest isoform per gene
    (tie-break on the ENSP string); unversioned = versionless ENSP -> first versioned ENSP in file order."""

    def __init__(self, path):
        self.seq, self.sym, self.ensg = {}, {}, {}
        self.gene_isoforms = collections.defaultdict(list)
        name, buf = None, []
        with open(path) as fh:
            for ln in fh:
                if ln.startswith(">"):
                    if name:
                        self.seq[name] = "".join(buf)
                    f = ln[1:].split()
                    name = f[0]
                    m = re.search(r"gene:(\S+)", ln)
                    g = m.group(1).split(".")[0] if m else ""
                    m = re.search(r"gene_symbol:(\S+)", ln)
                    s = m.group(1).upper() if m else ""
                    self.sym[name] = s
                    self.ensg[name] = g
                    buf = []
                else:
                    buf.append(ln.strip())
        if name:
            self.seq[name] = "".join(buf)
        for e in self.seq:
            self.gene_isoforms[self.gene_key(e)].append(e)
        self.longest = {g: max(v, key=lambda e: (len(self.seq[e]), e)) for g, v in self.gene_isoforms.items()}
        self.unversioned = {}
        for e in self.seq:
            self.unversioned.setdefault(e.split(".")[0], e)

    def gene_key(self, ensp):
        return self.sym.get(ensp) or self.ensg.get(ensp) or ""

    def resolve(self, ensp):
        """Accept a versioned or versionless ENSP; return the versioned key or None."""
        if ensp in self.seq:
            return ensp
        return self.unversioned.get(ensp.split(".")[0])
