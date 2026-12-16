"""Shared helpers of the rescue chain (core/rescue_evaluation).

config    -- rescue.config loader (sources scope.config), the Cfg dict, the FORBIDDEN guard
tsv       -- TSV read/write with the chain's comment-line and line-ending conventions
seq       -- FASTA, samtools faidx, jobnames, chromosome names, the proteome parser
intervals -- interval indexes (locus stabbing index, BED overlap, RepeatMasker coverage), locus merging
align     -- Biopython identity, GeneWise runner/parser, ssearch36 / tfasty36 runners (deterministic -z 3 statistics)
slurm     -- sacct wrappers and job-id bookkeeping for the reports

The entry modules (prepare_rescue_run.py, select_templates.py, filter_peptides_for_folding.py, assign_structure_calls.py, report.py) live in
<rescue folder>/scripts/ with this package beside them and import it as `from utils import ...`.
"""
