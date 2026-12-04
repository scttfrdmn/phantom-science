#!/usr/bin/env bash
# Sample read pairs from a run submitted as a coordinate-sorted CRAM (#39).
#
# Usage:
#   scripts/acceptance/illumina_sample_cram.sh ACCESSION PAIRS OUT REFERENCE.fa
#
# The ENA FASTQ of a run submitted as aligned reads (HGDP's lane CRAMs,
# PRJEB6463) is in coordinate order: its first reads are the start of chr1,
# so the first PAIRS pairs, which the calibration scripts take from FASTQ
# submissions (instrument order, the first tile), are one GC-rich stretch
# of one chromosome. This script takes PAIRS pairs from WINDOWS =
# PAIRS / PER_WINDOW windows spread evenly over the autosomes (chr1-22 of
# REFERENCE's .fai, by length): window i starts at (i + 0.5) G / WINDOWS of
# the autosomes' concatenated length G. Each window is read from the
# submitted CRAM over HTTPS with its index (samtools view -T REFERENCE, the
# CRAM's reference must match REFERENCE where it is read, which htslib checks
# by MD5) and cram_pairs.py keeps its first PER_WINDOW pairs in position
# order, both mates, in sequencing orientation. A window whose stream ends
# early (a dropped connection) is read again; a window too many of whose
# pairs are split (mates on other chromosomes or far apart: satellites, the
# edges of gaps and centromeres) moves on to 1 Mb past its first read, and
# one whose first slice does not decode against REFERENCE (htslib's MD5
# check: GRCh38 analysis sets mask regions that UCSC hg38 has) 1 Mb
# further, so where the windows end up depends on the data, not on the
# network. Windows already read into OUT.windows (an interrupted run) are
# kept. The
# pairs of the windows are written in window order to OUT_1.fastq and
# OUT_2.fastq; OUT.sampling.tsv lists the windows (where each was read, after
# how many tries and moves) and OUT.cram.tsv the CRAM's URL, md5 (ENA), read
# group and basecaller (the CRAM header).
#
# Environment: PER_WINDOW [2000]  JOBS [8] (windows read in parallel; ENA
# serves each connection at about 40 kB/s from here, so they add up).
# Needs curl, samtools (with libcurl) and python3.
set -euo pipefail

die() { echo "illumina_sample_cram.sh: $*" >&2; exit 1; }
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [[ "${1:-}" == --window ]]; then
	# --window URL CRAI REF N CHROM POS OUT_STEM: one window, retried.
	url=$2 crai=$3 ref=$4 n=$5 chrom=$6 pos=$7 stem=$8
	moves=0
	for try in $(seq 1 40); do
		rm -f "$stem"_1.fastq "$stem"_2.fastq
		# cram_pairs.py stops reading early, so samtools fails with SIGPIPE:
		# the window's status is cram_pairs.py's.
		set +e
		samtools view -T "$ref" -X "$url" "$crai" "$chrom:$pos-" 2>"$stem.log" |
			python3 -I "$here/calibrate/illumina/cram_pairs.py" "$n" "$pos" "$stem"_1.fastq "$stem"_2.fastq >"$stem.line"
		rc=${PIPESTATUS[1]}
		set -e
		if [[ $rc -eq 0 ]]; then
			printf '%s\t%s\t%s\t%s\t%s\n' "$chrom" "$pos" "$try" "$moves" "$(cat "$stem.line")" >"$stem.tsv"
			rm -f "$stem.line"
			exit 0
		fi
		if [[ $rc -eq 3 ]]; then
			pos=$(($(cut -f 6 "$stem.line") + 1000000))
			moves=$((moves + 1))
			continue
		fi
		if grep -q 'Please check the reference given is correct' "$stem.log"; then
			pos=$((pos + 1000000))
			moves=$((moves + 1))
			continue
		fi
		sleep $((try > 5 ? 15 : try * 3))
	done
	die "window $chrom:$pos failed 40 times; see $stem.log"
fi

[[ $# -eq 4 ]] || die "usage: $0 ACCESSION PAIRS OUT REFERENCE.fa"
acc=$1 pairs=$2 out=$3 ref=$4
per="${PER_WINDOW:-2000}"
jobs="${JOBS:-8}"
[[ -s "$ref.fai" ]] || die "$ref.fai missing (samtools faidx)"
((pairs % per == 0)) || die "PAIRS ($pairs) must be a multiple of PER_WINDOW ($per)"
windows=$((pairs / per))
for tool in curl samtools python3; do
	command -v "$tool" >/dev/null 2>&1 || die "$tool not found on PATH"
done

report="$out.ena.tsv"
curl -fsS --retry 5 --retry-all-errors \
	"https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$acc&result=read_run&fields=run_accession,submitted_ftp,submitted_md5,submitted_format&format=tsv" -o "$report" ||
	die "ENA file report for $acc failed"
meta() { awk -F'\t' -v k="$1" 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i } NR == 2 { print $c[k] }' "$report"; }
[[ "$(meta submitted_format)" == CRAM* ]] || die "$acc was submitted as $(meta submitted_format), not CRAM"
cram="$(cut -d';' -f1 <<<"$(meta submitted_ftp)")"
[[ "$cram" == *.cram ]] || die "$acc: submitted file $cram is not a CRAM"
url="https://${cram//#/%23}"
crai="$out.cram.crai"
curl -fsS --retry 8 --retry-all-errors -o "$crai" "$url.crai" || die "$url.crai: download failed"
header=""
for try in 1 2 3 4 5 6; do
	header="$(samtools view -H "$url" 2>/dev/null)" && [[ -n "$header" ]] && break
	sleep $((try * 3))
done
grep -q $'^@HD.*SO:coordinate' <<<"$header" || die "$url is not coordinate-sorted"
{
	printf 'key\tvalue\n'
	printf 'cram\t%s\n' "$url"
	printf 'cram_md5\t%s\n' "$(cut -d';' -f1 <<<"$(meta submitted_md5)")"
	printf 'read_group\t%s\n' "$(grep '^@RG' <<<"$header" | head -n 1 | tr '\t' ' ')"
	printf 'basecaller\t%s\n' "$(grep -E '^@PG.*ID:(basecalling|SCS)' <<<"$header" | tr '\t' ' ' | tr '\n' ';')"
	printf 'windows\t%s\n' "$windows"
	printf 'pairs_per_window\t%s\n' "$per"
} >"$out.cram.tsv"

tmp="$out.windows"
mkdir -p "$tmp"
# The windows: chromosome and start of each, from the lengths of the
# autosomes in the order chr1, chr2, ..., chr22.
awk -F'\t' -v w="$windows" '
	$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ { len[substr($1, 4) + 0] = $2; g += $2 }
	END {
		for (i = 0; i < w; i++) {
			x = int((i + 0.5) * g / w); j = 1
			while (x >= len[j]) { x -= len[j]; j++ }
			printf "%d\tchr%d\t%d\n", i, j, x + 1
		}
	}' "$ref.fai" >"$tmp/list.new"
[[ "$(wc -l <"$tmp/list.new" | tr -d ' ')" -eq "$windows" ]] || die "no autosomes chr1-chr22 in $ref.fai"
if [[ -f "$tmp/list.tsv" ]] && cmp -s "$tmp/list.new" "$tmp/list.tsv" && [[ "$(cat "$tmp/per" 2>/dev/null)" == "$per" ]]; then
	echo "Resuming: $(ls "$tmp" | grep -c '^w[0-9]*\.tsv$') windows read already"
else
	rm -f "$tmp"/w*
fi
mv "$tmp/list.new" "$tmp/list.tsv"
echo "$per" >"$tmp/per"
echo "Sampling $pairs pairs of $acc from $windows windows ($jobs at a time) ..."
while IFS=$'\t' read -r i chrom pos; do
	[[ -f "$tmp/w$i.tsv" ]] && continue
	printf '%s\0%s\0%s\0%s\0%s\0%s\0%s\0%s\0' --window "$url" "$crai" "$ref" "$per" "$chrom" "$pos" "$tmp/w$i"
done <"$tmp/list.tsv" | xargs -0 -n 8 -P "$jobs" "$0"

rm -f "$out"_1.fastq "$out"_2.fastq
printf 'window\tchrom\tstart\ttries\tmoves\tpairs\tregistered\tincomplete\tqc_fail\tduplicate\tfirst_read\n' >"$out.sampling.tsv"
for ((i = 0; i < windows; i++)); do
	cat "$tmp/w${i}_1.fastq" >>"$out"_1.fastq
	cat "$tmp/w${i}_2.fastq" >>"$out"_2.fastq
	printf '%s\t%s\n' "$i" "$(cat "$tmp/w$i.tsv")" >>"$out.sampling.tsv"
done
rm -rf "$tmp"
[[ "$(wc -l <"$out"_1.fastq | tr -d ' ')" -eq $((4 * pairs)) ]] || die "${out}_1.fastq does not hold $pairs reads"
echo "Wrote ${out}_1.fastq, ${out}_2.fastq and $out.sampling.tsv"
