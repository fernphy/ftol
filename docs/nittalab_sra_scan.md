# Scanning NCBI SRA for plastid data (sra_scan)

`_targets_sra.R` (targets project `sra_scan`) adds plastid data from public
fern SRA runs (genome skims and targeted capture) to the plastome track. The
reads in these runs include off-target plastid reads, but the runs are far
too big to download in full each release. Each run is therefore streamed
**once**, and only a small baited subset plus the assembled contigs are kept
for good. See fernphy/ftol#44 for the background and the prototype that chose
the methods (`scratch/sra_proto/FINDINGS.md` on the server).

## What it does

For every run matching the query in `sra_default_query`
(`R/setup_sra_functions.R`):

1. **Select runs** (`select_sra_runs()`):
   - Keep only paired-end, genomic, Illumina WGS or targeted-capture runs.
   - Keep one run per BioSample: the one with the most bases. Runs are
     never pooled across BioSamples, because some BioSamples mix
     individuals.
   - Keep at most `SRA_MAX_BIOSAMPLES` (3) BioSamples per NCBI taxon. WGS
     runs are preferred, then earlier releases, so already-scanned runs
     stay selected as new ones appear.
   - Drop any run listed in `data_raw/sra_runs_exclude.csv`.
2. **Stream and bait** (`bait_one_run()`, `R/sra_stream_bait.sh`):
   - `fastq-dump --stdout` streams up to `SRA_MAX_SPOTS` (20 M) read
     pairs straight into `bbduk` k-mer baiting (k=31) against the 79
     plastome reference alignments.
   - A small awk step in between passes only complete read pairs.
     `fastq-dump --split-spot` drops zero-length mates, and the singleton
     spots that leaves would shift every later pair out of register in
     bbduk's interleaved input (`pairing.log` counts the dropped spots).
   - Raw reads never reach disk. Typically < 2% of reads are kept, tens
     of MB per run.
   - Output: `<archive>/runs/<run>/{R1,R2}.fq.gz`, `stats.tsv` and
     the tool logs.
3. **Trim and assemble** (`assemble_one_run()`):
   - bbduk adapter, poly-G and quality trimming. Many SRA runs are
     untrimmed.
   - SPAdes `--careful`.
   - Output: contigs ≥ 200 bp in `<archive>/runs/<run>/contigs.fa`, named
     `<run>_c<i>`.
   - Runs with fewer than 2,000 baited reads are skipped. Assembly
     failures are recorded in `status`, not raised.
4. **Export** (`export_sra_contigs()`): writes
   `data_raw/sra/sra_plastid_contigs.fasta` and
   `data_raw/sra/sra_plastid_metadata.csv` (runinfo plus baiting and
   assembly stats), each via a temp file and rename.

Each run is its own dynamic branch, keyed only by its accession. A
`tar_make()` therefore streams only runs it has not seen before. Streaming
and assembly are separate targets, so changing the assembly step never
re-downloads anything. Each weekly run re-queries NCBI.

The first full scan (2026-11-12 to 11-14) took about 36 hours for 1,642
runs with 6 workers; 1,400 runs gave contigs (median 55 kb). After that, a
weekly run usually handles only a few new runs.

Failed branches are handled with `error = "null"`: the export is built from
the runs that worked, and the failed ones are retried on every run. Because
targets then records only "missing files" as the error, `bait_one_run()`
writes the real reason to `<archive>/failures/<run>.log`, and the cron log
prints those files.

At the end of the first scan, the main R process had grown to about 130 GB
and sat at 100% CPU for hours on the last target (`done_email`, a 2-second
job when built on its own). The cause is the crew stack in `renv.lock`
(targets 1.8.0, crew 0.10.0, mirai 1.3.0, nanonext 1.3.0): the main
process grows by about 30 MB per task sent to a worker and slows down as it
grows. In a test, 800 trivial tasks took 7.7 min and 24.8 GB, compared with
7 s and 0.2 GB on targets 1.12.0, crew 1.3.3, mirai 2.7.4 and nanonext
1.10.4. Weekly runs send only a few tasks, so they are not affected. If a
full re-scan stalls this way after `sra_export` has completed, stop it and
run `tar_make(names = "done_email", shortcut = TRUE)`, or upgrade the crew
stack first.

## Where things live

| What | Where |
|---|---|
| Per-run baited reads, contigs, stats (the only copy) | `/mnt/jnitta/project_data/ftol_sra/runs/<run>/` (NAS) |
| Baits (frozen) | `/mnt/jnitta/project_data/ftol_sra/baits/sra_baits_v1.fasta` |
| Exported files read by the main pipeline | `_targets/user/data_raw/sra/` |
| Runs never to scan | `_targets/user/data_raw/sra_runs_exclude.csv` (`run,reason`) |
| targets store | `_targets_sra_store/` |
| Tools (sra-tools, bbmap, SPAdes) | conda env `/env/sra` in the Docker image |

## Host crontab entry

```
0 6 * * 6 /usr/bin/flock -n /home/jnitta/ftol/.sra_scan.lock /home/jnitta/ftol/sra_scan_cron.sh >> /home/jnitta/ftol/logs/sra_scan_cron.log 2>&1
```

This runs weekly, on Saturdays at 06:00. `sra_scan_cron.sh` skips a tick:

- if the NAS isn't mounted;
- if the store was touched in the last hour, meaning a run is already in
  progress.

An email is sent only when the export changed.

To start a scan by hand (e.g. the first full scan, or to resume one that a
reboot killed, rather than waiting for Saturday), use the same lock so a cron
tick can't start a second copy. `SRA_FORCE=1` skips the "store touched in
the last hour" check, which would otherwise refuse to start right after a
stopped run:

```
tmux new-session -d -s sra_scan "SRA_FORCE=1 /usr/bin/flock -n /home/jnitta/ftol/.sra_scan.lock /home/jnitta/ftol/sra_scan_cron.sh >> /home/jnitta/ftol/logs/sra_scan_cron.log 2>&1"
```

Branches that finished are kept, so a resumed scan only redoes the runs that
were in flight.

## Common tasks

- **Dry run**: set `SRA_RUN_CAP=3`, `SRA_SEND_EMAIL=FALSE`, and scratch
  locations for `SRA_DATA_RAW`, `SRA_ARCHIVE_DIR` and `SRA_SCRATCH`. Then
  run `tar_make(script = "_targets_sra.R", store = <scratch store>)` in
  tmux. `scratch/sra_dry/run.sh` does this, mounting a host conda env for
  the tools.
- **A run keeps failing**: it errors after 3 tries and is retried on the
  next tick; see `<archive>/failures/<run>.log` for why. If it never
  succeeds (withdrawn, corrupt), add it to `sra_runs_exclude.csv` with a
  reason.
- **Re-stream one run** (e.g. its stored reads are bad): delete
  `<archive>/runs/<run>/` and invalidate its `sra_baited` branch (or change
  `bait_one_run()`, which makes every branch re-check its `stats.tsv`;
  those reruns are cheap and leave the assemblies untouched).
- **Mislabelled run**: exclude it from the main pipeline by adding the run
  accession to `accs_exclude.csv` (gene `plastome`). The main pipeline
  also drops SRA runs automatically when their loci match another family
  (`flag_sra_misidentified()`; see the `sra_plastome_misid` target).
- **Re-bait everything** (e.g. new reference alignments): set `SRA_BAITS`
  to a new file name such as `sra_baits_v2.fasta`. Every branch then
  rebuilds and re-streams its run, which takes days. Changing the
  reference alignments alone does *not* re-bait, by design.
- **Change the assembly step**: edit `assemble_one_run()`. Only the
  `sra_assembled` branches rebuild, from the stored baited reads.

## In the main pipeline

The `sra_plastid_metadata` and `sra_plastid_contigs_file` targets in
`_targets.R` read the export. The processing then goes as follows:

1. Runs released after the GenBank cutoff date are dropped, which keeps a
   release reproducible.
2. The remaining runs are added to the GenBank plastomes in
   `plastome_metadata_raw`, so their names are resolved the same way. New
   unresolved names surface at the usual name-resolution checkpoints.
3. Their contigs go through the same extraction as GenBank plastomes:
   miniprot for the 77 coding genes (all contigs of a run in one miniprot
   run; `extract_cds_miniprot()`), and superCRUNCH for the two spacers.
4. One sequence per run and locus: `qc_plastome_cds()` keeps the
   best-scoring CDS that passes the frame and length QC, and
   `collapse_sra_contigs()` keeps the longest spacer hit.
5. SRA runs are dropped if they are flagged as misidentified
   (`flag_sra_misidentified()`), if they conflict with GenBank data of the
   same species or look cross-contaminated (`check_sra_conflicts()`;
   flagged runs in `results/sra_runs_flagged.csv`), or if they have fewer
   than 20 loci.
6. `select_plastome_seqs()` then picks the best accession per species from
   GenBank and SRA together.

Before a main run, check that `data_raw/sra/` is up to date. Don't let a
scan export while the main pipeline is running.
