"""Interval structures of the chain.

StabIdx     any-overlap stabbing index over half-open [start, end) intervals with payloads (the flanked loci; hits are streamed against it)
Bed         sorted BED intervals per chromosome (0-based half-open) with a max-length back-off; overlap queries take 1-based inclusive [s, e]
Rmsk        RepeatMasker BED: covered fraction of [s, e] and the dominant class|family
merge_blind single-linkage merge of (start, end, payload) on one chromosome: a new cluster starts when start > running_end + gap
"""
import bisect
import collections


class StabIdx:
    def __init__(self):
        self.pay = collections.defaultdict(list)

    def add(self, c, s, e, payload=None):
        self.pay[c].append((s, e, payload))

    def build(self):
        self.sorted_pay, self.starts, self.pmaxend = {}, {}, {}
        for c, iv in self.pay.items():
            iv = sorted(iv)
            pm, m = [], -1
            for _, b, _ in iv:
                m = b if b > m else m
                pm.append(m)
            self.sorted_pay[c], self.starts[c], self.pmaxend[c] = iv, [a for a, _, _ in iv], pm
        return self

    def which(self, c, s, e):
        """All payloads whose [start,end) overlaps [s,e).  O(log n + k) via prefix-max ends."""
        iv = self.sorted_pay.get(c)
        if not iv:
            return []
        st, pm = self.starts[c], self.pmaxend[c]
        i = bisect.bisect_left(st, e) - 1
        out = []
        while i >= 0 and pm[i] > s:
            a, b, p = iv[i]
            if b > s and a < e:
                out.append(p)
            i -= 1
        return out


def build_loci_index(loci, flank):
    """loci = [(locus_id, chrom, start, end)] with 1-based inclusive coords -> StabIdx over the flanked loci (bare chromosome names)."""
    ix = StabIdx()
    for lid, chrom, s, e in loci:
        c = chrom[3:] if chrom.startswith("chr") else chrom
        ix.add(c, max(0, s - 1 - flank), e + flank, lid)
    return ix.build()


class Bed:
    def __init__(self, path, chroms=None):
        self.iv = collections.defaultdict(list)
        for ln in open(path):
            c = ln.rstrip("\n").split("\t")
            if chroms and c[0] not in chroms:
                continue
            self.iv[c[0]].append((int(c[1]), int(c[2]), c[3] if len(c) > 3 else ""))
        for c in self.iv:
            self.iv[c].sort()
        self.st = {c: [x[0] for x in v] for c, v in self.iv.items()}
        self.ml = {c: max(b - a for a, b, _ in v) for c, v in self.iv.items()}

    def overlapping(self, chrom, s, e):
        """names of the intervals overlapping 1-based inclusive [s, e], in BED order (duplicates kept)."""
        v = self.iv.get(chrom, [])
        if not v:
            return []
        i = bisect.bisect_left(self.st[chrom], s - 1 - self.ml[chrom])
        out = []
        while i < len(v) and v[i][0] < e:
            if v[i][1] > s - 1:
                out.append(v[i][2])
            i += 1
        return out

    def genes(self, chrom, s, e):
        return set(self.overlapping(chrom, s, e))

    def names(self, chrom, s, e):
        return sorted(set(self.overlapping(chrom, s, e)))


class Rmsk:
    def __init__(self, bed, chroms):
        self.iv = collections.defaultdict(list)
        with open(bed) as fh:
            for ln in fh:
                c = ln.split("\t", 4)
                if c[0] in chroms:
                    self.iv[c[0]].append((int(c[1]), int(c[2]), c[3]))
        for c in self.iv:
            self.iv[c].sort()
        self.starts = {c: [x[0] for x in v] for c, v in self.iv.items()}

    def frac(self, chrom, s, e):
        """fraction of 1-based inclusive [s,e] covered by repeats + the dominant class|family
        (scan starts 50 intervals before the first start >= s-1: the production look-back heuristic, kept as is)."""
        s0, e0 = s - 1, e
        v, st = self.iv.get(chrom, []), self.starts.get(chrom, [])
        i = max(0, bisect.bisect_left(st, s0) - 50)
        cov, by, last = 0, collections.Counter(), s0
        while i < len(v) and v[i][0] < e0:
            a, b, name = v[i]
            a2, b2 = max(a, last), min(b, e0)
            if b2 > a2:
                cov += b2 - a2
                by["|".join(name.split("|")[:2])] += b2 - a2
                last = b2
            i += 1
        top = by.most_common(1)
        return cov / max(1, e0 - s0), (top[0][0] if top else "")


def merge_blind(intervals, gap):
    out, cur, cur_end = [], [], None
    for s, e, p in sorted(intervals, key=lambda x: (x[0], x[1])):
        if cur and s > cur_end + gap:
            out.append(cur)
            cur, cur_end = [], None
        cur.append((s, e, p))
        cur_end = e if cur_end is None else max(cur_end, e)
    if cur:
        out.append(cur)
    return out
