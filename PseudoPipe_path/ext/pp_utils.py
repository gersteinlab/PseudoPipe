# pp_utils.py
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

def calculate_overlap_level(ps, pe, gs, ge):
    """Returns level. 1-based inclusive coordinates."""
    # Length of pseudogene
    L_p = pe - ps + 1
    # Length of GENCODE gene
    L_g = ge - gs + 1
     # Length of intersection 
    L_n = max(0, min(pe, ge) - max(ps, gs) + 1)

    # Intersection over Union (Jaccard Similarity)
    IoU = L_n / (L_p + L_g - L_n)

    if IoU >= 0.95:
        return 1
    elif IoU >= 0.7:
        return 2
    elif IoU >= 0.5:
        return 3
    elif IoU >= 0.1:
        return 4
    else:
        return 5

def parse_gencode(gtf_path):
    genes = defaultdict(lambda: defaultdict(list))
    print(f"[INFO] Parsing GENCODE: {gtf_path}", file=sys.stderr)
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"): continue
            cols = line.rstrip().split("\t")
            if len(cols) < 9 or cols[2] != "transcript" or "pseudogene" not in cols[8]:
                continue
            gid = "unknown"
            for a in cols[8].split(";"):
                # We extract gene_id from GENCODE to use for matched_id
                if "gene_id" in a:
                    gid = a.strip().split()[1].replace('"', '').split('.')[0]
            genes[cols[0]][cols[6]].append({'id': gid, 'start': int(cols[3]), 'end': int(cols[4])})
    return genes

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