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

- 2026-11-18: Step 2 result: **C-S is recovered on the exemplar set**, with
  SH-aLRT/UFBoot 100/100 both with all outgroups (256 tips) and without the
  far ones (252 tips). Each tree took about 25 min at 8 threads. So C-S
  doesn't depend on dense sampling, SRA runs or bryophyte/algal outgroups.
  It is in the GenBank plastome data under the current method. Equisetales
  is not sister to the other ferns in either tree, unlike the full
  1,790-tip tree.

- 2026-11-19: Step 3, first pass:
  - **141 of the 256 exemplar plastomes have no gene annotations.**
    GenBank marks them all UNVERIFIED (144 UNVERIFIED in all). These are
    mostly recent (MT/MW/OM/OR accessions) and mostly Polypodiales (111
    of 161). Cyatheales has 20 of 24 annotated and Salviniales 8 of 10.
    Gleicheniales (0 of 4) and Matoniales (0 of 3) have none.
  - In the annotated CDS, leptosporangiate ferns often have internal stop
    codons in the DNA (about 23–31% of genes in Cyatheales, Salviniales,
    Polypodiales and Hymenophyllales). This is expected from U-to-C RNA
    editing. Eusporangiate ferns and lycophytes have almost none.
    Translations for amino-acid analyses must therefore treat those stops
    as unknown (X), or use the annotated protein.
  - Bug fixed: the frozen superCRUNCH locus lengths were all 0, which also
    made the per-genus exemplar choice arbitrary. Re-frozen; the exemplar
    set and the baseline trees are being rebuilt.
  - Added a baseline on annotated (verified) plastomes only, to see
    whether C-S depends on the UNVERIFIED records.
  - Unannotated plastomes will be annotated with miniprot (reference
    proteins from annotated relatives). miniprot 0.18 and MACSE 2.07 (for
    Step 4) go in a conda env `/env/cs`, in image
    `joelnitta/ftol:2026-11-19`.

  Note: GenBank has only 24 Cyatheales and 10 Salviniales plastomes. SRA
  adds more, but without annotations, so they can only be used in the
  current-method analyses (Steps 2 and 6).

- 2026-11-19: Step 2 rerun and Step 3 first results (exemplar set rebuilt
  with real locus lengths, still 256 taxa):
  - **C-S holds in all three baselines**, at SH-aLRT/UFBoot 100/100: all
    outgroups (256 tips), near outgroups (252) and **annotated plastomes
    only (116)**. So C-S does not come from the UNVERIFIED records.
  - 116 of 256 exemplar records have CDS annotations (2 of them
    UNVERIFIED); 140 are UNVERIFIED with none. The annotated CDS parse
    cleanly: 7,951 CDS from 108 accessions; 99.9% in frame; median length
    equals the reference gene; translations match the GenBank protein
    (median 100%).
  - Annotated CDS vs. superCRUNCH, for the 7,934 locus × accession pairs
    found by both: 80% agree in length within 10%. The rest are mostly
    longer in superCRUNCH, for two reasons:
    - the 8 intron-containing genes (rpl16, petD, petB, ycf3, rps16, atpF,
      clpP, ndhA) are extracted with their introns, 1.8–4.4× the CDS
      length;
    - another 7 genes (rpoC1, ndhK, atpA, petL, petN, ndhC, psbT) run
      10–35% into flanking sequence.

    So the current matrix mixes intron and spacer sequence into "gene"
    loci. The annotation/codon matrix (Step 4) removes that.
  - Next: Step 4 on the 116 annotated plastomes first; miniprot annotation
    of the other 140 afterwards, to restore taxon sampling.

- 2026-11-19: 8 annotated records (MF177089–MF177095: four *Azolla* and
  *Salvinia cucullata*; and three Schizaeales) name their CDS only by
  /product, with no /gene, so Step 3 found no genes in them. Genes are now
  also named from the product, using the gene most often given that product
  in the other records. Salviniales in the annotation matrix goes from 3 to
  8 species.

  Step 4 set up: one CDS per species × gene (pseudogenes, out-of-frame CDS
  and CDS < 0.5× or > 1.5× the gene's median length dropped); translated
  with stops as X; aligned with MAFFT L-INS-i; codons threaded back
  (checked exact); amino-acid columns with < 10% occupancy trimmed with
  their codons (in rpoC1 that drops 186 of 895 columns but 0.4% of the
  residues). Outputs: codon and amino-acid alignments, gene × codon
  position and per-gene partition files. A tree on the codon matrix with
  the baseline model and settings isolates the effect of the matrix.

- 2026-11-19: Step 4 first result. The codon matrix has 116 tips × 57,444
  columns (77 genes; 8,437 CDS used). With the baseline model and settings
  (unpartitioned GTR family), **C-S drops from 100/100 to 88.4/92**
  (SH-aLRT/UFBoot), against 100/100 for the superCRUNCH matrix on the
  same 116 tips. Ferns minus Equisetales drops to 7.8/53. So removing
  introns and flanking sequence and aligning by codon weakens C-S, before
  any model change. Step 5 (partitioned and LBA-robust models) is next.

- 2026-11-20: Step 5 results (codon matrix, 116 tips; SH-aLRT/UFBoot).
  Run on the codon matrix only: the superCRUNCH matrix has no codon
  frame. Summary table: `_targets/user/results/cs/step5_summary.csv`.

  | Run | Sister of Cyatheales | Support |
  |---|---|---|
  | a: all positions, gene × position, MFP+MERGE | Salviniales | C-S 36.1/68 |
  | b: positions 1+2 only | Polypodiales | C+P 100/100, core lepto. 39.4/64 |
  | c: 1+2 + RY-coded 3rd | Polypodiales | C+P 100/100, core lepto. 40.2/73 |
  | d: AA LG+C60+F+G PMSF (LG+F+G guide, has C-S) | Salviniales | C-S 99.6/99 |
  | d2: as d, guide tree from run e (S+(C+P)) | Salviniales | C-S 62.5/71 |
  | e: AA by gene, MFP+MERGE | Polypodiales | C+P 100/100, core lepto. 37.7/62 |

  ("core lepto." = Salviniales + Cyatheales + Polypodiales as a clade. C+P
  is the node that separates S+(C+P) from C-S.)

  - Partitioning by codon position weakens C-S, and without the raw 3rd
    positions (b, c) the conventional S+(C+P) wins with C+P at 100/100;
    what becomes weakly supported is the core leptosporangiate clade
    itself (whether Salviniales groups with C+P at all).
  - AA under C60 still gives C-S, but its support depends strongly on the
    PMSF guide tree (99/99 vs 62/71). The d/d2 likelihoods are not
    comparable (different site profiles). AA partitioned by gene (e)
    gives S+(C+P). d has a lower BIC than e on the same data.
  - Equisetales is sister to Psilotales + Ophioglossales in every Step 5
    tree (it was sister to the other ferns in the baselines).
  - So no single model removes C-S cleanly: the signal for Salviniales'
    position is weak and model-dependent once the matrix is cleaned. Next:
    Step 7 topology tests (AU of C-S vs S+(C+P) under each data type) and
    per-gene / per-position site-likelihood differences, then Step 6.

- 2026-11-20: Step 7 results (codon matrix, 116 tips). h1 = C-S,
  h2 = S+(C+P), h3 = S-P; ML trees constrained to each, models fixed to
  the Step 5 best fit. Files: `_targets/user/results/cs/step7_*.csv`.

  AU tests (p-AU; ΔlnL from the best tree in parentheses):

  | Data | h1 C-S | h2 S+(C+P) | h3 |
  |---|---|---|---|
  | a: all positions | **0.59** (0) | 0.42 (4.0) | <0.001 |
  | b: positions 1+2 | 0.38 (4.6) | **0.62** (0) | <0.001 |
  | c: 1+2 + RY3 | 0.39 (4.6) | **0.61** (0) | <0.001 |
  | d: AA C60, d's profiles (C-S guide) | **0.98** (0) | 0.02 (58.7) | <0.001 |
  | d2: AA C60, d2's profiles (S+(C+P) guide; trees from d) | **0.68** (0) | 0.32 (12.6) | <0.001 |
  | e: AA by gene | 0.41 (5.9) | **0.59** (0) | <0.001 |

  - S-P is rejected everywhere. C-S vs S+(C+P) is not resolved: ΔlnL
    4–6 over ~57,000 sites, neither rejected, except C60 with profiles
    from a C-S guide tree (d; not significant with d2's profiles).
  - Genes split evenly (34–38 favour C-S, 39–43 S+(C+P), per data type).
    No few genes dominate (top 5 = 26% of the summed |ΔlnL|, data a). The
    genes most for C-S are the same in every data type (rpoC2, cemA,
    rpoA, ccsA, ndhF, ycf4) and C60 roughly doubles their signal; the
    ones most against are photosynthesis/ATP synthase genes (rpoB, psaA,
    atpA, atpB, psbC).
  - By codon position (data a): positions 1 and 3 each favour C-S by ~5
    lnL units, position 2 favours S+(C+P) by ~6.
  - The FTOL Sanger coding loci (atpA, atpB, rbcL, rps4) favour
    S+(C+P) under every data type (ΔlnL −0.3 to −7.8); matK is mixed.
  - Concordance on the gene x position tree (a) / AA (e), 77 gene trees:
    gCF C-S 29.9 / 20.8, C+P 27.3 / 31.2, S-P 11.7 / 3.9 (the rest
    paraphyletic); sCF C-S 36.3 / 35.8, C+P 34.3 / 40.0, S-P 29.3 /
    24.5.
  - So once introns and flanking sequence are removed, the plastid coding
    genes do not resolve C-S vs S+(C+P): a very short internode with
    gene-level signal split both ways. The 100/100 for C-S in the current
    method comes from the noncoding parts of the superCRUNCH loci plus an
    unpartitioned model.

- 2026-11-20: Literature check (Zotero collection "FTOL C-S: Salviniales
  placement literature"; PDFs in `_targets/user/data_raw/cs/literature/`).
  Support for Cyatheales + Polypodiales (C+P), read from the text or main
  figures (supplement-only results not checked):

  | Study | Data | Salviniales spp. | C+P support |
  |---|---|---|---|
  | Pryer et al. 2001 | rbcL, atpB, rps4, 18S | few | BS 90 |
  | Pryer et al. 2004 | rbcL, atpB, rps4, 18S | 4 | PP 0.69 / MLBS 59 / MPBS 61 |
  | Schuettpelz & Pryer 2007 | rbcL, atpB, atpA (400 spp.) | 5 | MLBS 99 |
  | Rai & Graham 2010 | 17 plastid genes + noncoding, GTR+I+G | 2 | MLBS 89 |
  | Lu et al. 2015 | plastomes, 48 / 64 genes | few | BS 100 / 82 |
  | Kuo et al. 2018 | 71 plastid CDS | 1 | 100 (1st+2nd, AA, codon); 3rd positions alone <50 (read from Fig. 3) |
  | Du et al. 2022 | 86 plastid CDS, codon-aligned; GHOST, partitioned, 1+2, BI | several | 100 in all |
  | Rothfels et al. 2015 | 25 nuclear genes | 2 | 65 (concat.) / 57 (ASTRAL) |
  | Qi et al. 2018 | 146 nuclear genes, ML | 3 | 100 |
  | Shen et al. 2018 | 2391 / 1334 nuclear genes, ASTRAL + concat. | 3 | 100 / 100 |
  | Pelosi et al. 2022 | 2884 nuclear loci, ASTRAL | several | S+(C+P) recovered (support in suppl.) |
  | Nitta et al. 2022 (FTOL v1) | superCRUNCH plastome loci + Sanger | — | **C-S, UFBoot 100** |

  - Early multilocus plastid and the first nuclear study gave weak C+P
    (57–69); support rose to 99–100 with larger data sets (plastid CDS and
    nuclear). Korall et al. 2006 and Lu et al. 2015 also note the early
    weak support.
  - No study read here recovers C-S except FTOL itself (since v1).
  - Du et al. 2022 is close to Steps 4–5 (codon-aligned CDS, partitioned,
    1+2 only, site-heterogeneous GHOST) with broad family sampling, and
    gets C+P at 100. Kuo et al. 2018 find 3rd positions alone do not
    support C+P, as in Step 5.
  - Correction to earlier notes: in Step 5 b, c and e, C+P had UFBoot
    100, i.e. as high as in the literature; only AU/concordance show that
    the margin over C-S is thin.

- 2026-11-21: Step 8, the ported main-pipeline method on all 256
  exemplars (miniprot CDS with the frozen reference proteins, MAFFT
  `--auto` codon alignment, frozen partition scheme with RY-coded 3rd
  positions; `_targets_cs.R` step8_*). C-S is gone: Cyatheales sister to
  Polypodiales (UFBoot 100), core leptosporangiates 100. Equisetales is
  sister to Psilotales + Ophioglossales (UFBoot 96; also found in plastid
  studies, Lu et al. 2015, Gitzendanner et al. 2018); Hymenophyllales and
  Gleicheniales order weakly supported (54–56). Unannotated plastomes
  yield a median of 76 of 77 genes; QC dropped 132 of 19,361 CDS (mostly
  frameshifts). Next: full plastome tree in the main pipeline
  (docs/plastome_cds_plan.md, Step 7.2).

- 2026-11-21: Ported to the main pipeline (`docs/plastome_cds_plan.md`
  Steps 1–5). On the main store, 1,750 species (604 from SRA) x 56,970
  sites; full plastome tree started 13:04 JST. Results and the open
  Equisetales question are tracked in the port plan.
