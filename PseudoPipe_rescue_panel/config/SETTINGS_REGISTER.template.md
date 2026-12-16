# Pseudopipe_rescue_panel settings register (rescue folder copy; frozen by `prepare_rescue_run.py register --freeze` at `runRescuePanel.sh init`)

This rescue folder runs the version of record (configuration S1 + the OD-18 parent-CDS guard, frozen 2026-09-22, run
genome-wide 2026-09-22 to 2026-09-29). Every scientific knob below is read from `rescue.config` and
`scope.config` in this rescue folder; both files and this register are md5-frozen in `logs/register_md5.txt`, and
`filter_peptides_for_folding.sbatch` refuses to launch the structure steps when they changed. The only permitted later changes are
forecast keys appended by `prepare_rescue_run.py forecast` and lines in the `## Revisions` section (`prepare_rescue_run.py register --revise`).

| # | knob | value | where |
|---|---|---|---|
| 1 | front end | not-in-v1 -> RepeatMasker-clean (repeat_overlap_frac < 0.5) -> no protein_coding CDS overlap; pool D = identity < 0.70 | filter_candidates.sh |
| 2 | selector | frozen `config/selector_config.json` (merge gap 1000, topn 15, topn_blast 15, pad 2000, max window 35,001, timeout 900 s) | select_templates.sbatch |
| 3 | Gate S (short-challenger gate) | challenger accepted if pep >= 30 aa and >= 0.5 x incumbent pep | RESCUE_GATE_S_* |
| 4 | Gate P (promiscuous-parent gate) | changed parent rejected if its gene wins >= 3 swaps in the chromosome's pool and winner identity < 0.90 | RESCUE_GATE_P_* |
| 5 | pre-fold filter F15 | Tier A = pep >= 60 aa and bits >= 25; bounds 30 <= pep <= 1400 | RESCUE_BITS_MIN, RESCUE_TIERA_MIN_AA, RESCUE_PEP_MAX_AA |
| 6 | OD-18 parent-CDS guard | remove (per locus) iff object_in_parent_gene and no stop, no shift, ident_w > 0.90 | RESCUE_OD18_MAX_IDENT |
| 7 | MSA | public ColabFold MMseqs2 server (uniref + environmental), resume loop | run_msa.sbatch, msa_resume_loop.sh |
| 8 | fold | ColabFold 1.5.5, alphafold2_ptm, 3 models, 3 recycles, rank by pLDDT; chunks of 16, 4 concurrent | run_alphafold.sbatch |
| 9 | fold recognition | Foldseek easy-search -s 9.5 -e 100 --max-seqs 2000 vs CATH50 -> PDB -> AFDB/Swiss-Prot | run_foldseek.sbatch |
| 10 | CALL P0 (the CALL rule) | DISORDERED if conf_pct < 15 and longest run < 50 (pLDDT > 70); STRUCT_RESCUE if E <= 1e-3 and 3Di-TM >= 0.50; STRUCT_HIT if E <= 1e-3 | core/rescue_evaluation/foldrec.py |
| 11 | peptide | the locus's own GeneWise peptide (one per locus) | filter_peptides_for_folding.py |
| 12 | STOP gate | Tier A > 2.0 x forecast, forecast = round(199/451 x n_loci) | RESCUE_STOP_FACTOR, prepare_rescue_run.py forecast |

No deviation from the genome-wide run is scientific: paths, cluster settings and lab-only mechanisms only.

## Revisions
- **Revision 1**: frozen at `runRescuePanel.sh init`.
