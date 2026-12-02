# Nuclear-track prototype: findings (2026-12-02)

These are the results of the prototype behind `_targets_nuc.R`. The
prototype scripts (`run_reads.sh`, `run_genome.sh`, `run_capture_compare.sh`,
...) are in `scratch/nuc_proto/` on the server, which git does not track. The
reference is archived at `/mnt/jnitta/project_data/ftol_nuclear/ref/`; to
rebuild it, run `R/build_nuc_ref.R`, and check it against
`_targets/user/data_raw/nuc_ref/nuc_ref_manifest.csv`.

What was tested: which public data types can give the 401 GoFlag ∩ fermilies
nuclear loci for a nuclear fern tree, and with which methods. Capture data
was not retested here: the fermilies `sra` project already showed that
HybPiper works on GoFlag capture runs.

- **Reference:** `_targets/user/data_raw/nuc_ref/nuclear_targets.{fasta,faa}`.
  - It has 401 loci and 28,880 sequences, all in frame.
  - It is byte-identical to
    `fermilies/data_intermediate/sra/fermilies_shared_targets.fasta`.
  - Its provenance is recorded in `nuc_ref_manifest.csv`.
- **Data:** `/mnt/jnitta/project_data/ftol_nuclear/proto/`, with runs under
  `runs/` and assemblies under `genomes/`.
- **Scripts:**
  - `run_reads.sh`: SRA stream, fastp, then HybPiper 2.3.4. WGS reads use DNA
    targets with bwa; RNA-seq reads use protein targets with diamond.
  - `run_genome.sh`: NCBI datasets download, then miniprot through
    `nuc_extract_assembly()`, which reuses `parse_miniprot_gff()`.
- **Conditions:** everything ran niced, at 8 threads, alongside the main FTOL
  run.

## Public data inventory (NCBI, 2026-12-02)

| Source | Runs / assemblies | Taxa | Verdict |
|---|---|---|---|
| Targeted capture, confirmed GoFlag BioProjects | 1,317 | ~830 | **main source**; expected to keep growing |
| Targeted capture, probe set unknown or not GoFlag | 120 | 15 | test with HybPiper |
| Targeted capture, never checked (PRJNA900075, PRJNA432105, PRJNA1127622) | 244 | 64 | test with HybPiper |
| RNA-seq (`transcriptomic`, Illumina) | 2,051 | 340 | **usable**; about half of the loci |
| Genome assemblies (Polypodiopsida) | 35 records | ~16 spp. | **usable**; nearly complete for chromosome-level assemblies |
| TSA assemblies | 23 | not checked | probably usable (same route as genomes) |
| WGS | ~1,100 | ~325 | **not usable with HybPiper** at typical depth |

- The capture inventory comes from the #44 runinfo snapshot, classified with
  `fermilies/data_local/goflag_sra_studies.csv`.
- RNA-seq is very uneven across studies: PRJEB72795 alone has 412 runs, and
  216 taxa have only one run.

## Results

### RNA-seq: HybPiper with protein targets (diamond)

| Sample | Order | Gbp | Loci (of 401) | Reads mapped | Time (min) |
|---|---|---|---|---|---|
| *Dicksonia antarctica* (SRR2103698) | Cyatheales | 4.0 | 284 | 150k | 48 |
| *Danaea nodosa* (1KP) | Marattiales | 2.8 | 253 | 171k | 33 |
| *Dipteris conjugata* (1KP) | Gleicheniales | 1.9 | 252 | 53k | 24 |
| *Anemia tomentosa* (1KP) | Schizaeales | 2.1 | 226 | 66k | 26 |
| *Botrypus virginianus* (1KP) | Ophioglossales | 2.4 | 187 | 60k | 28 |
| *Asplenium nidus* (1KP) | Polypodiales | 2.3 | 121 | 35k | 27 |
| *Hymenophyllum cupressiforme* (1KP) | Hymenophyllales | 2.1 | **30** | 14k | 24 |

- **Recovery.** The median is 226 loci (56%).
- **Length.** Recovered loci are full length: the median is about 165 bp,
  the same as the median reference sequence. The GoFlag loci are short
  single exons.
- ***Hymenophyllum*.** It had a similar read count, but only 14k reads hit
  the targets. This is a library or tissue problem, not a depth problem. A
  per-sample QC gate is needed, and other runs or a TSA assembly for the same
  taxon could replace it.
- **Paralog flags.**
  - Most samples have 5–11 loci flagged by HybPiper as possible paralogs.
  - *Dicksonia* has 33. This could be a real duplication, two alleles
    assembled separately, or deeper sequencing. It matters for the
    Cyatheales–Salviniales question.
- **Cross-check.** All 252 loci from 1KP *Dipteris conjugata* are also among
  the 401 from the *D. shenzhenensis* genome.

### Assemblies: miniprot (`nuc_extract_assembly()`)

| Assembly | Level | Loci | Mean coverage | Mean identity | Frameshifts | Near-best 2nd copy | Time (min) |
|---|---|---|---|---|---|---|---|
| *Dipteris shenzhenensis* GCF_047967505.1 | chromosome | 401 | 1.00 | 0.985 | 1 | 1 | 11 |
| *Lygodium microphyllum* GCF_053477565.2 | chromosome | 401 | 1.00 | 0.94 | 1 | 12 | 26 |
| *Azolla caroliniana* GCF_043228905.1 | scaffold | 376 | 0.94 | 0.93 | 0 | 28 | 4 |
| *Selaginella moellendorffii* GCF_000143415.4 (outgroup) | scaffold | 373 | 0.96 | – | 2 | **328** | 3 |
| *Polystichum acrostichoides* GCA_025802375.1 | scaffold, 0.45 Gb | 294 | 0.69 | 0.80 | 10 | 14 | 3 |

- **Time.** Most of each runtime is the download.
- ***Selaginella* second copies.** The 328 near-best second copies are
  expected. That assembly is known to contain both haplotypes. So high
  second-copy counts should be judged per assembly, and not read as
  paralogy.
- ***Polystichum*.** It is a fragmented, partial draft: 106 loci have less
  than 50% coverage. Filter hits per locus (for example coverage ≥ 0.5 and
  few frameshifts), and grade each assembly by its size relative to the
  expected genome size.
- **Identity to the reference.** It depends on which taxa are in the fermilies
  reference. *Dipteris* scores 0.985, probably because the reference has a
  close *Dipteris* sequence. So identity is not a neutral quality measure.

### WGS: HybPiper with DNA targets (bwa), *Lygodium japonicum* depth series

These are separate runs, not subsamples of one run. The coverage column
assumes about 4.75 Gbp 1C, from the *L. microphyllum* assembly.

| Run | Gbp | ~Coverage | Reads mapped | Loci assembled |
|---|---|---|---|---|
| SRR29127765 | 0.9 | 0.2× | 26k | 1 |
| SRR29127742 | 1.4 | 0.3× | 29k | 1 |
| SRR29127759 | 5.7 | 1.2× | 156k | 5 |
| SRR29127757 | 9.7 | 2× | 225k | 6 |
| *Asplenium viride* ERR14042666 | 1.2 | – | 4k | 1 |
| *Hymenophyllum exsertum* SRR40199895 | 40 | – | 22k | 3 |

- **Why it fails.** HybPiper's per-locus SPAdes assemblies abort ("Invalid
  kmer coverage histogram") at this depth. Typical fern skims (median 7.5
  Gbp against genomes of 5–50 Gbp) cannot be assembled de novo per locus.
- **The 9.7 Gbp run** spent 35 of its 68 minutes streaming the reads.
- **The 40 Gbp *H. exsertum* run** took 300 minutes: 195 streaming, 89 in
  HybPiper.
  - It mapped about 40× fewer reads to the targets per Gbp than
    *L. japonicum* (22k reads from 39.7 Gbp, against 225k from 9.7 Gbp).
    Only 139 loci had ≥ 10 reads, and 3 were assembled.
  - Depth cannot explain this. Possible causes, none checked:
    - bwa DNA mapping to a divergent filmy-fern reference (RNA-seq uses
      diamond on proteins instead);
    - an atypical library (organelle-enriched, contaminated, or Hi-C or
      mate-pair);
    - a large genome.
  - So it is not a clean deep-coverage test. Rerunning HybPiper with protein
    targets and diamond on this run would test the divergence explanation.
    That matters for divergent clades in capture data too.
- **L83.** Every thin skim recovers the same locus, L83, from 436 reads at
  0.3×. It is probably high copy number (a gene family or linked to repeats).
  Check it against paralog flags in the capture data, and consider excluding
  it.
- **Next step for WGS (optional).** Test reference-guided consensus (map
  reads to the closest reference, then call a consensus) on the saved
  *L. japonicum* reads. Check its accuracy against the *L. microphyllum*
  genome loci.

### k-mer pre-baiting of WGS reads (bbduk against the DNA targets)

| Setting | Reads kept | On-target reads kept |
|---|---|---|
| k=25 | 63% | about 2/3 (17k vs 26k mapped unbaited) |
| k=25, mkf=0.3 | 0.006% | about 1% (224 reads mapped) |

Neither setting works. Don't pre-bait. If disk is the limit, stream the reads
into HybPiper and delete them afterwards.

## Implications for the design

1. **GoFlag capture first.** Pick up new capture BioProjects automatically:
   run a test HybPiper on 2–3 runs, and accept the project if they recover
   ≥ 200 loci. Don't depend on a hand-curated list. Studies come in batches,
   one BioProject per paper.
2. **RNA-seq.** Use HybPiper with protein targets and diamond. Keep several
   candidate runs per taxon, and apply a per-sample gate (≥ 20% of loci).
   Expect about 50%.
3. **Assemblies.** Use miniprot. Filter hits per locus on coverage and
   frameshifts. Grade assemblies by completeness. Read second copies in the
   context of each assembly.
4. **WGS.** Drop it from HybPiper; reference-guided consensus is optional and
   comes later.
5. **Short loci (about 165 bp).** Gene trees will be weak, which hurts ASTRAL.
   - Test HybPiper supercontigs (exon plus flanking intron) on capture data.
   - Keep the concatenated tree, and wASTRAL's support weighting.
6. **Paralogs.** Use HybPiper's paralog warnings and `paralog_retriever`, plus
   the fermilies copy-divergence check. Pay attention to Cyatheales
   (*Dicksonia*: 33 flags) and L83.
7. **Compute.**
   - RNA-seq takes about 25–50 minutes per run, mostly streaming.
   - Assemblies take about 3–26 minutes, mostly downloading.
   - Capture runs are smaller, so they should be faster.
   - About 1,300 capture runs × about 10 minutes, at 6 workers, is about 1.5
     days.

## Capture: bwa (DNA targets) vs diamond (protein targets), 2026-12-02

The test used 9 GoFlag runs: 4 Hymenophyllaceae (PRJNA1404974),
2 Gleicheniaceae, 2 Thelypteridaceae and 1 Ophioglossaceae. Each run was
streamed and trimmed once, then run through HybPiper with both methods.
- Raw table: `capture_compare_results.tsv`.
- Script: `run_capture_compare.sh`.

| Sample | Clade | Gbp | bwa loci | diamond loci | bwa − diamond | Paralog warnings (bwa) | Minutes (bwa route, total) |
|---|---|---|---|---|---|---|---|
| *Goniopteris resiliens* | Thelypteridaceae | 0.16 | 401 | 401 | 0 | 56 | 9 |
| *Amauropelta cinerea* | Thelypteridaceae | 0.16 | 401 | 401 | 0 | 53 | 8 |
| *Sticherus hypoleucus* | Gleicheniaceae | 0.11 | 345 | 344 | +1 | 6 | 6 |
| *Vandenboschia birmanica* | Hymenophyllaceae | 1.23 | 308 | 299 | +9 | 26 | 11 |
| *Trichomanes pinnatum* | Hymenophyllaceae | 0.60 | 293 | 286 | +7 | 41 | 7 |
| *Didymoglossum curtii* | Hymenophyllaceae | 0.62 | 273 | 245 | +28 | 28 | 7 |
| *Abrodictyum rigidum* | Hymenophyllaceae | 0.71 | 217 | 188 | +29 | 9 | 6 |
| *Stromatopteris moniliformis* | Gleicheniaceae | 0.10 | 210 | 178 | +32 | 8 | 4 |
| *Ophioderma pendulum* | Ophioglossaceae | 0.15 | 199 | 181 | +18 | 18 | 4 |

- **Mapping method.** bwa is equal or better in all 9 samples and never
  worse. Its advantage is largest in divergent clades (+18 to +32 loci).
  **Use bwa with DNA targets for capture.** Keep diamond with protein targets
  for RNA-seq.
- **Recovery.** Capture recovers 199–401 loci (median 293, 73%) from only
  0.1–1.2 Gbp, above the RNA-seq median of 56%.
- **Runtime.** A sample takes about 7 minutes end to end (4–11). The backlog
  of about 1,300 runs at 6 workers is roughly 1–1.5 days.
- **Paralog warnings.** They range from 6 to 56 per sample, and track
  lineage and depth only partly: Thelypteridaceae ~55, *Trichomanes* 41,
  *Sticherus* 6 despite 194k mapped reads. Filter by how often a locus is
  flagged across samples, not by count per sample.
- **The *H. exsertum* WGS run.** Its poor result (see above) is not
  explained by bwa and divergence: bwa does well on filmy-fern capture data.
  It is probably the library.
