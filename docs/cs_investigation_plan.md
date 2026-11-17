# C-S investigation: plan

The FTOL plastome backbone recovers Cyatheales sister to Salviniales
("C-S"), with Polypodiales sister to that pair. Most recent phylogenomic and
plastome studies instead find Salviniales sister to Cyatheales +
Polypodiales. The 2026-11-17 plastome tree (1,790 tips, including 668 SRA
runs) gives C-S with UFBoot 100.

`docs/plastome_backbone_investigation.md` records eleven earlier attempts
that did not change this:
- partitioning and model choice;
- dropping 3rd codon positions, with three codon-aware aligners;
- three constraint strategies.

A colleague suggests that C-S is long-branch attraction, or rate
deceleration in Cyatheales. To reduce the noise they recommend:
- better partitioning and models;
- loci taken from reliable annotations;
- codon-aware alignment.

This plan tests those ideas. It concentrates on what was **not** tried
before.

## Questions

1. Does C-S depend on how loci are extracted (BLAST against reference
   alignments vs. annotated CDS) or aligned (nucleotide vs. codon-aware)?
2. Does C-S survive models that are robust to long-branch attraction (LBA):
   site-heterogeneous mixtures, amino acids, RY-coding?
3. Does C-S depend on taxon sampling: distant outgroups, long-branch
   Salviniales, slow Cyatheales?
4. Which genes and sites support C-S, and how strongly do the data reject
   the alternatives?

## Scope and constraints

- **Separate project.** It gets its own targets project, `cs_investigation`
  (`_targets_cs.R`, store `_targets_cs_store`, results in `results/cs/`).
  Nothing in the main pipeline changes until a result justifies it.
- **Frozen inputs.** The main store is being rebuilt during the ~11-day main
  run. So the project starts from files copied into `data_raw/cs/` once:
  the plastome metadata, the selected plastome accessions and the PPG
  taxonomy. It does not read the main store directly.
- **Reduced taxon set.** Trees on 1,790 tips take about 26 h. The
  experiments use about 300 tips, so each tree takes hours, not days.
- **CPU.** The main run uses 60 threads (10 IQ-TREE replicates × 6) on 56
  cores. The C-S jobs run under `nice -n 19` with at most 8 threads.
  Expect them, and the main run, to be somewhat slower. If the main run
  needs the CPU, pause C-S.

## Step 1: exemplar taxon set

- Use complete GenBank plastomes only: annotations are needed (Step 3),
  and SRA contigs have none. Take one per genus, choosing the most complete
  accession.
- Sample densely where it matters: every annotated plastome in Cyatheales
  and Salviniales, plus Polypodiales genera that break up long branches
  (Lindsaeaceae, Saccolomataceae, Dennstaedtiaceae).
- Outgroups in two tiers:
  - near: lycophytes, plus seed plants as needed;
  - far: bryophytes, *Zygnema*.

  Every analysis is run with and without the far tier, because distant
  outgroups are classic attractors of long branches.
- Expect about 250–350 tips.
- Output: `cs_taxa` and a table of taxa and accessions.

## Step 2: baseline

- Re-run the current FTOL method on the exemplar set: superCRUNCH loci,
  MAFFT, unpartitioned GTR+I+G (MFP within GTR).
- **If C-S does not appear here**, that is already a result: C-S then
  depends on dense sampling or on SRA/sparse taxa. Steps 6 and 7 then focus
  on which taxa produce it.
- Output: baseline tree and its support for the three candidate topologies.

## Step 3: annotation-based matrix

- Build loci from the GenBank feature tables of the exemplar accessions,
  not from BLAST hits:
  - the local restez database has the full records;
  - fall back to rentrez for records it lacks.
- QC each CDS:
  - length compared with the reference gene;
  - reading frame;
  - internal stop codons;
  - start and stop codons.
- Flag likely pseudogenes and mis-annotations.
- **Ferns have RNA editing, both U-to-C and C-to-U.** So internal stops and
  missing start codons in the DNA are not by themselves errors. Record them;
  don't drop them automatically.
- Compare with the superCRUNCH extraction for the same accessions: length,
  coverage and identity per locus. That measures how much noise the current
  method adds.
- Output: a QC report per locus and a matrix of CDS that pass.

## Step 4: codon-aware alignment

- Translate each CDS, align the amino acids (MAFFT L-INS-i), and
  back-translate to codons (pal2nal-style).
- Try MACSE on loci with frameshifts.
- **Keep all three codon positions.** This is the difference from
  approaches 5–8, which dropped the 3rd position.
- Trim alignment columns conservatively, one locus at a time.
- Output:
  - a nucleotide codon alignment;
  - an amino-acid alignment;
  - a partition file by gene × codon position.

## Step 5: partitions and models

Run each analysis on both alignments: the current-method matrix from Step 2
and the annotation/codon matrix from Step 4.

| Run | Data | Model |
|---|---|---|
| a | nucleotide | gene × codon position partitions, `MFP+MERGE` with `-rcluster 10` |
| b | nucleotide | codon positions 1+2 only, partitioned |
| c | nucleotide | 3rd positions RY-coded, 1+2 as nucleotides |
| d | amino acid | LG+C60+F+G via PMSF (guide tree from LG+F+G) |
| e | amino acid | partitioned by gene, best empirical model per gene |

- Run d (site-heterogeneous) is the main LBA test. On about 300 tips C60
  is feasible with PMSF.
- For each run record:
  - the C-S node and its support (UFBoot + SH-aLRT);
  - the position of Equisetales;
  - log-likelihood and BIC.

## Step 6: taxon sampling

Starting from the best model in Step 5:
- drop the far outgroups;
- remove Salviniales lineages one at a time (Salviniaceae and Marsileaceae
  in turn), and if needed keep only the shortest-branched Salviniales;
- thin Cyatheales to the most rapidly evolving lineages;
- remove taxa with long root-to-tip distances (top 5%).

If C-S disappears in a predictable way, that points to LBA or rate
deceleration as the cause.

## Step 7: signal diagnostics

- Use topology tests for the three candidate arrangements of Cyatheales,
  Salviniales and Polypodiales:
  - run a constrained ML search for each alternative;
  - then run AU, SH and KH tests (`-zb 10000 -au`).
- Compute gene and site concordance factors (gCF, sCF) on the best tree,
  from per-gene trees.
- Work out the difference in site-wise log-likelihood (`-wsl`) between C-S
  and S-(C+P), per gene and per codon position. This shows whether a few
  genes or the 3rd positions drive C-S.
- Look at rate and saturation: root-to-tip distances per order, and
  saturation plots per codon position.

## Decision points

- **C-S disappears under the cleaner matrix and/or LBA-robust models
  (Steps 3–5).** Port the winning extraction, alignment and model choices
  into the main pipeline for a later release. Test them on the full taxon
  set first, as an ~1–2 day plastome tree.
- **C-S depends on outgroups or particular taxa (Step 6).** Change the
  sampling of the FTOL backbone, e.g. drop the far outgroups.
- **C-S persists through everything, supported by many genes (Step 7).**
  Treat it as a real plastome signal. Document it as a paper-sized
  result, possibly comparing it with nuclear data, and keep FTOL as it is.

## First tasks (while the main run is going)

1. Freeze inputs into `data_raw/cs/`, and set up `_targets_cs.R` /
   `_targets.yaml` entry.
2. Step 1 taxon selection, and check which accessions have usable CDS
   annotations.
3. Step 2 baseline tree on the exemplar set.
4. Step 3 CDS extraction and QC.

Steps 4–7 depend on what Steps 2 and 3 show.

## Status log

- 2026-11-18: plan written. The next main run keeps the backbone as
  estimated (option 1: C-S kept; the constraint collapses UFBoot < 90).
  Main run launched with `run.sh` (image `joelnitta/ftol:2026-11-16`).
- 2026-11-18: project set up:
  - `_targets_cs.R`, `R/cs_functions.R`, store `_targets_cs_store`;
  - frozen inputs in `_targets/user/data_raw/cs/`, including the plastome
    alignment the main run built that morning.

  Step 1: 256 exemplar taxa. That is 19 outgroups (4 of them far), every
  GenBank Cyatheales (24) and Salviniales (10) species, and one
  accession per genus otherwise.

  Step 2 baseline is running, with and without the far outgroups.

  Note: GenBank has only 24 Cyatheales and 10 Salviniales plastomes. SRA
  adds more, but without annotations, so they can only be used in the
  current-method analyses (Steps 2 and 6).
