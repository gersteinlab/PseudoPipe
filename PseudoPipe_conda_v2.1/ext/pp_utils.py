# pp_utils.py
import gzip
import re
import sys
import csv
from collections import defaultdict

def calculate_overlap_metrics(ps, pe, gs, ge):
    """Returns (level, iou). 1-based inclusive coordinates."""
    # Length of pseudogene
    L_p = pe - ps + 1
    # Length of GENCODE gene
    L_g = ge - gs + 1
     # Length of intersection 
    L_n = max(0, min(pe, ge) - max(ps, gs) + 1)

    # Intersection over Union (Jaccard Similarity)
    IoU = L_n / (L_p + L_g - L_n)

    if IoU >= 0.95:
        return 1, IoU
    elif IoU >= 0.7:
        return 2, IoU
    elif IoU >= 0.5:
        return 3, IoU
    elif IoU >= 0.1:
        return 4, IoU
    else:
        return 5, IoU

def normalize_chrom(name):
    """Chromosome key for matching calls to reference records: drop a leading
    "chr" and treat M and MT as the same sequence."""
    name = name[3:] if name.startswith("chr") else name
    return "MT" if name == "M" else name

PSEUDOGENE_TYPE_KEYS = ("transcript_type", "transcript_biotype", "gene_type", "gene_biotype")

def parse_gencode(gtf_path):
    """Reference pseudogene transcripts from a GTF (plain or gzipped), keyed by
    normalized chromosome and strand. A transcript counts as a pseudogene when
    its biotype (transcript_type/_biotype, else gene_type/_biotype) ends in
    "pseudogene", e.g. processed_pseudogene or polymorphic_pseudogene."""
    genes = defaultdict(lambda: defaultdict(list))
    print(f"[INFO] Parsing reference annotation: {gtf_path}", file=sys.stderr)
    opener = gzip.open if str(gtf_path).endswith(".gz") else open
    with opener(gtf_path, "rt") as f:
        for line in f:
            if line.startswith("#"): continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "transcript":
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]*)"', cols[8]))
            biotype = next((attrs[k] for k in PSEUDOGENE_TYPE_KEYS if k in attrs), "")
            if not biotype.endswith("pseudogene"):
                continue
            # drop the version but keep suffixes such as _PAR_Y
            gid = re.sub(r"\.\d+(?=_|$)", "", attrs.get("gene_id", "unknown"))
            genes[normalize_chrom(cols[0])][cols[6]].append({'id': gid, 'start': int(cols[3]), 'end': int(cols[4])})
    return genes

def best_reference_match(chrom, strand, ps, pe, reference):
    """Best-overlapping reference pseudogene on the same strand.

    Returns (level, iou, gene_id). The lowest level wins; ties at the same
    level go to the higher IoU. gene_id is None unless level <= 3 (Known)."""
    best_lvl, best_iou, best_id = 5, 0.0, None
    for g in reference.get(normalize_chrom(chrom), {}).get(strand, []):
        if g['start'] <= pe and g['end'] >= ps:
            lvl, iou = calculate_overlap_metrics(ps, pe, g['start'], g['end'])
            if lvl < best_lvl or (lvl == best_lvl and iou > best_iou):
                best_lvl, best_iou, best_id = lvl, iou, g['id']
    return best_lvl, best_iou, (best_id if best_lvl <= 3 else None)

def load_pghum_mapping(pghum_txt_path):
    mapping = {}
    print(f"[INFO] Loading PGHUM IDs from: {pghum_txt_path}", file=sys.stderr)
    
    with open(pghum_txt_path, 'r') as f:
        # Read the first line to get headers
        header_line = f.readline().strip()
        if not header_line:
            return mapping
        
        # Split header by any whitespace
        headers = header_line.split()
        
        # Determine column indices
        try:
            # Handle possible '#chr' or 'chr'
            chr_idx = next(i for i, h in enumerate(headers) if 'chr' in h.lower())
            start_idx = headers.index('start')
            end_idx = headers.index('end')
            strand_idx = headers.index('strand')
            id_idx = 0 # Usually the first column 'id'
        except (ValueError, StopIteration) as e:
            print(f"[ERROR] Missing required headers in {pghum_txt_path}: {e}", file=sys.stderr)
            return mapping

        # Process the rest of the lines
        for line in f:
            parts = line.strip().split()
            if len(parts) < len(headers):
                continue
                
            try:
                # Create the coordinate key
                chrom = parts[chr_idx]
                start = int(parts[start_idx])
                end = int(parts[end_idx])
                strand = parts[strand_idx]
                pghum_id = parts[id_idx]
                
                key = (chrom, start, end, strand)
                mapping[key] = pghum_id
            except ValueError:
                # This skips lines where start/end aren't numbers (like extra headers)
                continue
                
    return mapping