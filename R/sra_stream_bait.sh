#!/usr/bin/env bash
# Stream one paired-end SRA run from NCBI through bbduk k-mer baiting, keeping
# only reads that match the plastid baits. Raw reads never touch disk.
# Called by bait_one_run() (R/setup_sra_functions.R).
#
# Usage: sra_stream_bait.sh <run> <max_spots> <baits.fa> <outdir> [threads]
# Writes <outdir>/R1.fq.gz, <outdir>/R2.fq.gz, <outdir>/bait.log,
# <outdir>/pairing.log and <outdir>/fastq-dump.err. Exit status is non-zero
# if fastq-dump, the pairing filter or bbduk failed.
#
# Do NOT add --readids: the .1/.2 mate suffixes it appends break read pairing
# in SPAdes --careful (see fernphy/ftol#44).
#
# fastq-dump --split-spot omits zero-length mates, so some spots come out as
# a single read. bbduk int=t pairs reads by position, so one such singleton
# shifts every later "pair" onto reads from two different spots (and bbduk
# errors at the end if the total is odd). The awk step therefore passes
# only consecutive records with the same spot name, dropping singletons.
set -uo pipefail
run=$1; max_spots=$2; baits=$3; outdir=$4; threads=${5:-4}
mkdir -p "$outdir"

fastq-dump --stdout --split-spot --skip-technical -X "$max_spots" "$run" \
  2> "$outdir/fastq-dump.err" |
  awk -v logf="$outdir/pairing.log" '
    { rec[NR % 4] = $0 }
    NR % 4 == 0 {
      split(rec[1], h, " "); spot = h[1]
      cur = rec[1] "\n" rec[2] "\n" rec[3] "\n" rec[0]
      if (have && spot == prev_spot) {
        print prev; print cur; have = 0; pairs++
      } else {
        if (have) single++
        prev = cur; prev_spot = spot; have = 1
      }
    }
    END {
      if (have) single++
      printf "pairs\t%d\nsingletons_dropped\t%d\n", pairs, single > logf
    }' |
  bbduk.sh -Xmx4g ref="$baits" k=31 hdist=0 threads="$threads" \
    in=stdin.fq int=t overwrite=t \
    outm="$outdir/R1.fq.gz" outm2="$outdir/R2.fq.gz" \
    2> "$outdir/bait.log"
status=("${PIPESTATUS[@]}")
if [[ ${status[0]} -ne 0 || ${status[1]} -ne 0 || ${status[2]} -ne 0 ]]; then
  echo "fastq-dump exit ${status[0]}, pairing exit ${status[1]}," \
       "bbduk exit ${status[2]}" >&2
  exit 1
fi
