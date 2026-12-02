# Plan: CDS-based plastome backbone (port of the C-S investigation)

Status (2026-11-21): decisions made; Steps 1–5 and 7.1 done; Step 7.2 (full
plastome tree) running; Steps 7.3, 7.4 and 8 to do. Nothing committed yet
since `7185f65`. Background and evidence: `docs/cs_investigation_plan.md`
(Steps 3–8 and the literature check). The earlier attempts are in
`docs/plastome_backbone_investigation.md`.

## Why

The plastome backbone recovers Cyatheales sister to Salviniales (C-S) at
UFBoot 100, and has done since FTOL v1. The C-S investigation showed that
this comes from the current matrix and model, not from the plastid coding
signal:

- superCRUNCH loci carry introns and flanking sequence (Step 3), and the
  plastome matrix also includes two spacers (trnL-trnF, rps4-trnS);
- on codon-aligned CDS with codon-position partitions, without raw 3rd
  positions (Step 5 b, c) or as amino acids (e), Cyatheales + Polypodiales
  (C+P) gets UFBoot 100, as in the published plastid-CDS and nuclear
  studies (e.g. Du et al. 2022, Shen et al. 2018);
- no other study checked recovers C-S.

Why the earlier 3rd-position attempts (`plastome_backbone_investigation.md`,
approaches 5–8) did not work: they started from the superCRUNCH loci, which
include introns and flanks and do not start in frame, so the "3rd
positions" removed were arbitrary and the noncoding signal stayed in.

Because plastome nodes with UFBoot >= 90 are fixed in the Sanger tree, the
backbone method decides this node in the final FTOL.

## Scope

Only the plastome track and the plastome backbone tree change. The Sanger
matrix, its alignment, the constraint cutoff (90) and everything after the
constraint stay as they are.

| | Before | Now |
|---|---|---|
| Plastome gene extraction | superCRUNCH (dc-megablast, `-m span`) on 77 genes + 2 spacers | miniprot (reference proteins) on the 77 genes; superCRUNCH only for the 2 spacers, which only the Sanger matrix uses |
| SRA contigs | `collapse_sra_contigs()`: longest hit per run x locus | genes: best miniprot score per run x gene (in `qc_plastome_cds()`); spacers: `collapse_sra_contigs()` as before |
| Plastome matrix | 77 genes + 2 spacers, nucleotide MAFFT per locus | 77 genes, codon-aligned (translate, MAFFT `--auto` on amino acids, thread codons back) |
| Model | unpartitioned, GTR family chosen by MFP | fixed partition scheme (gene x codon position, merged), chosen once on the C-S exemplar set |
| 3rd positions | raw | RY-coded binary partition |

The plastome sequences of the five Sanger coding loci (atpA, atpB, matK,
rbcL, rps4), which replace GenBank Sanger loci for plastome species, also
come from the new extraction.

## Decisions (all made 2026-11-21)

1. **3rd codon positions: RY-coded** (R = 0, Y = 1) as a binary partition
   (GTR2+FO+G4), as in Step 5 c. Dropping them (Step 5 b) gave the same
   C+P 100/100 and nearly the same AU result; on the exemplars c gave 104
   vs 102 nodes with UFBoot >= 95, so the choice matters little. RY-coding
   reduces composition bias and saturation at 3rd positions while keeping
   transversion information. References for the paper:
   - Woese et al. 1991, doi:10.1016/s0723-2020(11)80311-5
   - Phillips & Penny 2003, doi:10.1016/s1055-7903(03)00057-5
   - Phillips et al. 2004, doi:10.1093/molbev/msh137
   - Ishikawa et al. 2012, doi:10.4137/ebo.s9017
   - Cox et al. 2014, doi:10.1093/sysbio/syt109

   No reference shows a benefit specifically for shallow nodes.
2. **Extraction: miniprot for all accessions**, not GenBank annotations
   where present. It treats GenBank plastomes and SRA contigs the same way
   (unannotated and UNVERIFIED plastomes and SRA contigs have no
   annotation), and annotation quality varies.
3. **Published plastome alignment: the full codon alignment** (all
   positions as nucleotides) in `ftol_plastome_alignment.fasta.gz`, with
   `ftol_plastome_parts.csv` giving locus, start and end. Each locus starts
   at codon position 1, so codon positions follow from the start column.
   Document that the tree used positions 1+2 as nucleotides and RY-coded
   3rd positions. Only the published file differs from the analysed
   matrices, not the analysis.

## Steps

### 1. Image (done)

- `run.sh` uses `IMAGE_TAG=joelnitta/ftol:2026-11-19`, which adds miniprot
  and MACSE under `/env/cs` (conda env). Its R library matches `renv.lock`
  (the 2026-11-16 image only had two extra unlocked packages). The pipeline
  calls miniprot by full path (`/env/cs/bin/miniprot`, default of
  `run_miniprot()`).

### 2. Reference proteins (done; frozen input)

- `data_raw/ref_proteins/plastid_ref_proteins.faa`: 7,807 proteins
  (md5 59d0d686c90b911c527e990886245ba6), headers `>gene|accession`. Built
  in `_targets_cs.R` (target `ref_proteins_file`, written to
  `results/cs/plastid_ref_proteins.faa`) from the annotated CDS of the
  C-S exemplars that passed the Step 4 QC, translated with code 11
  (internal stops become X, terminal stop dropped), and copied by hand to
  `data_raw/` to freeze it. The main pipeline reads it as a `tar_file`.
- Only CDS within 5% of their gene's median length are kept: longer or
  shorter annotations made miniprot over-extend or clip genes.
- Validation (8,437 genes, leave-genus-out, against the GenBank
  annotations): 75% identical; 85.6% identical or differing only at the
  ends; 7.9% codon-level internal indels; 6.2% other internal differences
  (mostly in-frame exon-boundary differences); ~0.6% out of frame (dropped
  by the QC); 0.3% not found.
- miniprot settings: default `-F` and `-B`; `-j 0` turns off the splice
  model, which assumes eukaryotic introns and misplaced plastid intron
  junctions. RNA-editing stops are handled in the QC (below), not by
  lowering `-F`.

### 3. Extraction in the main pipeline (done)

- `plastome_fasta_batches` (40 batches by genome) →
  `plastome_cds_hits` = `extract_cds_miniprot()` (2 threads per branch).
  miniprot runs once per genome (all contigs of an SRA run together),
  because `--outs` reports each protein's hits near its best score across
  the whole run; batching many genomes into one run lost genes.
- `plastome_cds_qc` = `qc_plastome_cds()`: one CDS per accession x gene
  (SRA contigs collapse to their run), terminal stop removed. Every
  contig-level hit gets a reason, and the best-scoring hit that passes is
  kept (since 2026-11-27; before, the best hit was picked first, so a
  failing one hid a passing hit on another contig). It drops:
  - paralog hits (since 2026-11-27, see below);
  - frameshifts;
  - CDS not a multiple of 3;
  - more than 10 internal stops (RNA editing leaves some);
  - CDS shorter than 0.1x or longer than 1.5x the gene's median length
    (the median is over the best hit per accession x gene). The low
    minimum keeps partial SRA genes, which are still in frame.

  Per-gene QC table: `results/plastome_cds_qc.csv` (columns `contig` and
  `shadow_of` added).
- **Paralog hits (fixed 2026-11-27).** miniprot reports the best alignment
  per contig and gene, so a protein also aligns to its paralog, e.g. psaA
  to the psaB gene at about 0.5 identity. When an assembly lacked the real
  gene (fragmented SRA runs, and one GenBank record, MT900019 psaB), the
  paralog was kept as the gene. 79 such hits went into the first v1.10.1
  plastome tree (65 same-contig shadows, almost all psaA/psaB, plus 14
  found by the reciprocal check; 70 in SRA runs, 9 in GenBank). The
  shared psaB sequence made a 16-tip artificial Thelypteridaceae clade at
  UFBoot 100, which `non_mono_check` caught. Two checks now drop them:
  - `drop_paralog_shadows()`: another gene's hit on the same contig has a
    higher score and a higher identity and contains the hit's sequence
    (anchor k-mers). Requiring the higher identity keeps genes that really
    overlap, e.g. psbD/psbC.
  - `find_reciprocal_paralogs()`: hits below the gene's 1% identity
    quantile among GenBank plastomes are aligned again to all reference
    proteins, one miniprot run per hit, because hits in a shared run
    compete through `--outs`. A hit is a paralog if another gene's protein
    scores higher with at least 0.1 more identity.

  This catches fragments whose own protein's alignment miniprot had
  dropped. 14 hits are flagged, including 8 low-identity GenBank hits
  lying over another gene (e.g. "ndhF" over rbcL).
  - Effect on the matrix: 79 paralog hits removed; 236 genes (all SRA)
    recovered by the best-passing rule; 41 changed (mostly a shadow
    replaced by the real gene from another contig).
  - Tested in `tests/testthat/test-qc_plastome_cds.R`, run by the
    `unit_tests` target.
  - Known limit: the per-genome miniprot run still drops a protein's
    weaker alignments to other contigs of the same SRA run (`--outs`), so
    a gene split over several contigs keeps only its best contig.
- `plastome_genes_extracted` binds these genes with the two spacers from
  the superCRUNCH target (now mapped over `target_spacers` only). Then
  `flag_sra_misidentified()`, `check_sra_conflicts()`,
  `filter_sra_plastome_genes()` (`min_loci = 20`) and
  `select_plastome_seqs()` run unchanged.
- Results on the main store (2026-11-21): 209,897 CDS, 99.1% pass the QC
  (0.9% frameshifts; RNA-editing stops 0.01%). GenBank plastomes: median
  77 of 77 genes (1,853 accessions). SRA runs: median 59 genes
  (IQR 38–74); 1,164 of 1,287 have >= 20; 1,107 kept after the SRA checks.
  Matrix: 1,750 species (604 from SRA) x 56,970 sites.
- SRA checks vs the superCRUNCH run (`results/sra_runs_flagged.csv`, 83
  runs): 17 runs flagged as misidentified; 59 flagged by the conflict
  check, 57 of them also flagged before. Of the 26 no longer flagged
  (mostly Gymnosphaera and Thelypteridaceae, flagged on rbcL), 10 now
  match GenBank at 98.6–100% (the old rbcL was probably from misassembled
  contigs), and 16 cannot be compared any more because their rbcL now
  fails the frame QC (13 of them) or is missing. They stay in for now;
  the fast-tree `non_mono_check` (Step 7.3) is the check on them. Option
  if needed: let `check_sra_conflicts()` also use CDS that failed the
  frame QC (for comparison only); this is upstream of `plastome_tree`.

### 4. Plastome matrix (done)

- `plastome_cds_unaligned` (plastome species, genes only, minus
  `species_to_remove_custom`), grouped by gene →
  `plastome_cds_aligned` = `align_codons_tbl()`: translate (code 11),
  MAFFT `--auto` on amino acids (L-INS-i is too slow for ~1,800
  sequences), thread codons back, drop amino-acid columns with < 10%
  occupancy (with their codons).
- `plastome_codon_matrix` = `concat_codon_alignments()`: the nucleotide
  matrix (`plastome_alignment`) plus the parts table
  (`plastome_parts_table`).
- The Sanger path (`plastid_genes_unaligned_full` → `sanger_alignment`)
  stays as it is: nucleotide MAFFT of Sanger + plastome sequences of the
  five coding loci and the two spacers.

### 5. Partition scheme (done; frozen input)

- `data_raw/plastome_partition_scheme.csv` (columns group, model, member):
  the merged gene x position scheme chosen on the C-S exemplar matrix
  (Step 5 c, `step5/c/run.best_scheme.nex`), 31 groups (p01–p31) over 77
  genes x positions 1 and 2, plus `ry3`. Model names only; IQ-TREE
  re-estimates parameters on the full matrix.
- `write_plastome_tree_inputs()` writes `nt12.fasta`, `ry3.fasta` and
  `partitions.nex` to `intermediates/iqtree/plastome/`. Genes missing from
  the scheme (none so far) go to the largest group of the same codon
  position.
- Re-choose the scheme only when the gene set changes.

### 6. Backbone tree (running)

- `plastome_tree` = `run_iqtree_files()`: IQ-TREE with
  `-p partitions.nex -B 1000 -seed 20220123`, 12 threads, consensus tree as
  before; `constraint_tree` unchanged (UFBoot >= 90).
- Runtime: the old unpartitioned tree took 29 h; the partitioned run needs
  ~10 GB RAM. Started 2026-11-21 13:04 JST.

### 7. Validation (before a release run)

1. Exemplar check (done, 2026-11-21; `_targets_cs.R` step8_*): the ported
   method on all 256 exemplars gives C+P at UFBoot 100 and core
   leptosporangiates 100. Equisetales is sister to Psilotales +
   Ophioglossales (UFBoot 96; also in some plastid studies), not to the
   other ferns as is conventional. Unannotated plastomes yield a median of
   76 of 77 genes.
2. Full plastome tree (`tar_make(names = "plastome_tree")`, in tmux,
   running): C+P support, position of Equisetales, number of nodes with
   UFBoot >= 90 vs the current tree, and any order/family-level changes vs
   the last release. If Equisetales again groups with Psilotales +
   Ophioglossales at UFBoot >= 90, decide whether to keep that node out of
   the constraint (an explicit list of plastome clades never to fix),
   accept it, or investigate it further. Not decided yet.
3. Fast Sanger tree and `non_mono_check` with the new constraint; triage
   as usual (including the 16 SRA runs above that the conflict check can
   no longer test).
4. Only then remove `_targets/user/.main_pipeline_hold` (with the user's
   go-ahead) for the Sanger ML run.

### 8. Documentation and release prep (to do)

- Changelog (method change, why, effect on the C-S node).
- Publish the two new frozen inputs (reference proteins, partition scheme)
  with the other raw data on FigShare (`R/publish_figshare.R` uploads only
  a fixed list now), and record their hashes as `snapshot_ftol_data.R`
  does for `ref_aln` (fernphy/ftol#48). `docs/raw_data_README.md` already
  describes them.
- ftol_data README: the plastome alignment is now the codon alignment of
  77 genes (no spacers), with the parts table described above.
- Status entry in `docs/cs_investigation_plan.md` closing the
  investigation, with the remaining optional step (6: taxon sampling) left
  as future work.

## Order of work and timing

| Step | Work | Compute | Status |
|---|---|---|---|
| 1–2 | image bump, reference proteins, miniprot validation | hours | done |
| 3–4 | extraction and matrix targets | ~1.3 h on the main store | done |
| 5 | freeze scheme | minutes | done |
| 7.1 | exemplar check | ~1 h | done |
| 6, 7.2 | full plastome tree | 1–2+ days | running |
| 7.3 | fast tree + monophyly check | ~4 h | to do |
| — | Sanger ML run (release) | ~10 days | on hold |

## Risks

- RNA editing: checked in the validation; internal stops rarely cause
  losses (26 CDS of ~210,000 dropped for too many stops).
- Sparse SRA runs: fewer genes per run than GenBank plastomes (median 59
  vs 77), but 1,164 of 1,287 runs still pass `min_loci = 20`.
- The SRA conflict check relies mostly on rbcL; where the new rbcL fails
  the frame QC, a run can no longer be tested (see Step 3).
- A partitioned backbone tree on ~1,750 tips may take several days.
