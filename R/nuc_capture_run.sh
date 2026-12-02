#!/usr/bin/env bash
# Extract the nuclear loci from one paired-end SRA capture run:
# stream (fastq-dump) -> fastp -> HybPiper assemble (bwa, DNA targets) ->
# collect compact outputs. Called by nuc_capture_one_run()
# (R/setup_nuc_functions.R), which handles retries and moves the result into
# the archive.
#
# Usage: nuc_capture_run.sh <run> <targets.fasta> <workdir> [threads]
# Needs fastq-dump, fastp and hybpiper on PATH (set by the caller).
#
# Writes to <workdir>:
#   exons.fasta        one record per recovered locus, header ">L<N>"
#   supercontigs.fasta exon + flanking intron per locus, header ">L<N>"
#   paralogs.fasta     all paralog copies HybPiper kept, ">L<N>|<copy>"
#                      (copy = "main", "0", "1", ...)
#   paralog_long.txt   loci with long-paralog warnings (one per line)
#   paralog_depth.txt  loci with paralog warnings by contig depth
#   gene_read_counts.tsv, fastp.json, pairing.log, *.log
#   hybpiper.tar.gz    HybPiper sample folder without the BAM or per-locus
#                      reads (enough to rerun paralog_retriever)
# Raw and trimmed reads are deleted before exit.
#
# The pairing filter is the one in R/sra_stream_bait.sh: fastq-dump
# --split-spot omits zero-length mates, so singletons are dropped to keep
# R1/R2 in step (fernphy/ftol#44).
set -uo pipefail
run=$1; targets=$2; wd=$3; threads=${4:-8}
mkdir -p "$wd"
cd "$wd" || exit 1
sample=hp

# 1. Stream, keeping only complete pairs, split into R1 / R2
fastq-dump --stdout --split-spot --skip-technical "$run" 2> fastq-dump.err |
  awk -v logf=pairing.log '
    { rec[NR % 4] = $0 }
    NR % 4 == 0 {
      split(rec[1], h, " "); spot = h[1]
      cur = rec[1] "\n" rec[2] "\n" rec[3] "\n" rec[0]
      if (have && spot == prev_spot) {
        print prev > "/dev/fd/3"; print cur > "/dev/fd/4"; have = 0; pairs++
      } else {
        if (have) single++
        prev = cur; prev_spot = spot; have = 1
      }
    }
    END {
      if (have) single++
      printf "pairs\t%d\nsingletons_dropped\t%d\n", pairs, single > logf
    }' 3> >(gzip -1 > raw_R1.fq.gz) 4> >(gzip -1 > raw_R2.fq.gz)
status=("${PIPESTATUS[@]}")
wait
if [[ ${status[0]} -ne 0 || ${status[1]} -ne 0 ]]; then
  echo "stream failed: fastq-dump exit ${status[0]}, pairing exit ${status[1]}" >&2
  exit 1
fi

# 2. Trim
fastp -w "$threads" -i raw_R1.fq.gz -I raw_R2.fq.gz -o R1.fq.gz -O R2.fq.gz \
  --detect_adapter_for_pe --trim_poly_g -j fastp.json -h fastp.html \
  2> fastp.log || { echo "fastp failed" >&2; exit 1; }
rm -f raw_R1.fq.gz raw_R2.fq.gz

# 3. HybPiper (bwa + DNA targets: equal or better than diamond on capture,
#    scratch/nuc_proto/FINDINGS.md)
hybpiper assemble -r R1.fq.gz R2.fq.gz -t_dna "$targets" --bwa \
  --prefix "$sample" --cpu "$threads" > hybpiper.log 2>&1 ||
  { echo "hybpiper assemble failed" >&2; rm -f R1.fq.gz R2.fq.gz; exit 1; }
rm -f R1.fq.gz R2.fq.gz

# 4. Collect compact outputs
: > exons.fasta; : > supercontigs.fasta; : > paralogs.fasta
for g in "$sample"/L*/; do
  gene=$(basename "$g")
  seqdir="$g$sample/sequences"
  if [[ -s $seqdir/FNA/$gene.FNA ]]; then
    awk -v id="$gene" '/^>/{print ">" id; next} {print}' \
      "$seqdir/FNA/$gene.FNA" >> exons.fasta
  fi
  if [[ -s $seqdir/intron/${gene}_supercontig.fasta ]]; then
    awk -v id="$gene" '/^>/{print ">" id; next} {print}' \
      "$seqdir/intron/${gene}_supercontig.fasta" >> supercontigs.fasta
  fi
  if [[ -s $g$sample/paralogs/${gene}_paralogs.fasta ]]; then
    # HybPiper names copies "<sample>.main", "<sample>.0", ...
    awk -v id="$gene" '/^>/{split($1, a, "."); print ">" id "|" a[2]; next}
                       {print}' \
      "$g$sample/paralogs/${gene}_paralogs.fasta" >> paralogs.fasta
  fi
done
cp "$sample/gene_read_counts.tsv" . 2>/dev/null || : > gene_read_counts.tsv
grep -o 'L[0-9]*$' "$sample/${sample}_genes_with_long_paralog_warnings.txt" \
  2>/dev/null | sort -u > paralog_long.txt || : > paralog_long.txt
# The contig-depth CSV has one row per locus, ending in True or False
grep 'True$' \
  "$sample/${sample}_genes_with_paralog_warnings_by_contig_depth.csv" \
  2>/dev/null | grep -o 'gene L[0-9]*' | sed 's/gene //' | sort -u \
  > paralog_depth.txt || : > paralog_depth.txt

# 5. Archive the HybPiper folder without the bulky intermediates
rm -f "$sample/$sample.bam" "$sample"/L*/L*_interleaved.fasta
rm -rf "$sample"/L*/L*_spades
tar -czf hybpiper.tar.gz "$sample" && rm -rf "$sample"
