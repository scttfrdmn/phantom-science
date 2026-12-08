#!/usr/bin/env bash
# Sample read pairs from windows of a run's SRA spots (#39, #43).
#
# Usage:
#   scripts/acceptance/illumina_sample_sra.sh ACCESSION PAIRS OUT
#
# A run submitted as a coordinate-sorted BAM without an index (the Illumina
# Platinum Genomes HiSeq 2000 runs, PRJEB3381: NA12877_S1.bam and so on) has
# its ENA FASTQ in the BAM's order, and the BAM starts with chrM: the first
# 200,000 pairs of ERR194146 are mitochondrial reads. NCBI's SRA copy of the
# run keeps that order, and fastq-dump reads any range of its spots over
# HTTPS. This script takes PAIRS pairs from WINDOWS = PAIRS / PER_WINDOW
# windows spread evenly over the paired spots: window i starts at spot
# 1 + floor((i + 0.5) P / WINDOWS), so the windows follow the run's
# coverage, chrM and the unmapped pairs in their share. P is where the
# run's pairs end: the SRA loader puts the reads it could not pair at the
# end (the last 1.0-1.5 % of ERR194146's 821,838,230 spots), and P is found
# by bisection on 10-spot probes between spot 1 and the last of the N spots
# (ENA's read_count), to within N / (10 WINDOWS) spots. Each window is read
# with fastq-dump --split-3
# (the mates of a spot to OUT_1 and OUT_2, spots with one read apart, as
# at the run's end), PER_WINDOW spots at a time from its start, until it
# holds PER_WINDOW pairs; a window whose read fails (a dropped connection)
# is read again. Windows already read into OUT.windows (an interrupted run)
# are kept. The pairs are written in window order to OUT_1.fastq and
# OUT_2.fastq, named ACCESSION.SPOT/1 and /2 (the SRA copy has no Illumina
# read names); OUT.sampling.tsv lists the windows (first and last spot
# read, tries, pairs kept, single reads passed over) and OUT.sra.tsv the
# spots, the paired spots P, the SRA file read and the fastq-dump version.
#
# Environment: PER_WINDOW [2000]  JOBS [8] (windows read in parallel).
# Needs curl and fastq-dump (NCBI sra-tools) with network access to NCBI.
set -euo pipefail

die() { echo "illumina_sample_sra.sh: $*" >&2; exit 1; }

if [[ "${1:-}" == --window ]]; then
	# --window ACCESSION N SPOTS FIRST OUT_STEM: one window, retried.
	acc=$2 n=$3 spots=$4 first=$5 stem=$6
	got=0 single=0 next=$first tries=0
	: >"$stem"_1.fastq
	: >"$stem"_2.fastq
	while ((got < n)); do
		((next <= spots)) || die "window from spot $first: the run ends after $got pairs"
		last=$((next + n - 1 < spots ? next + n - 1 : spots))
		d="$stem.d"
		ok=""
		for try in $(seq 1 20); do
			tries=$((tries + 1))
			rm -rf "$d"
			if fastq-dump --split-3 -N "$next" -X "$last" --defline-seq '@$ac.$si/$ri' --defline-qual '+' -O "$d" "$acc" >"$stem.log" 2>&1; then
				ok=1
				break
			fi
			sleep $((try > 5 ? 15 : try * 3))
		done
		[[ -n "$ok" ]] || die "spots $next-$last of $acc failed 20 times; see $stem.log"
		if [[ -s "$d/${acc}_1.fastq" ]]; then
			k=$(($(wc -l <"$d/${acc}_1.fastq") / 4))
			[[ $(($(wc -l <"$d/${acc}_2.fastq") / 4)) -eq $k ]] || die "spots $next-$last: unequal mates"
			take=$((k < n - got ? k : n - got))
			head -n $((4 * take)) "$d/${acc}_1.fastq" >>"$stem"_1.fastq
			head -n $((4 * take)) "$d/${acc}_2.fastq" >>"$stem"_2.fastq
			got=$((got + take))
		fi
		if [[ -s "$d/$acc.fastq" ]]; then
			single=$((single + $(wc -l <"$d/$acc.fastq") / 4))
		fi
		next=$((last + 1))
	done
	rm -rf "$d" "$stem.log"
	printf '%s\t%s\t%s\t%s\t%s\n' "$first" "$((next - 1))" "$tries" "$got" "$single" >"$stem.tsv"
	exit 0
fi

[[ $# -eq 3 ]] || die "usage: $0 ACCESSION PAIRS OUT"
acc=$1 pairs=$2 out=$3
per="${PER_WINDOW:-2000}"
jobs="${JOBS:-8}"
((pairs % per == 0)) || die "PAIRS ($pairs) must be a multiple of PER_WINDOW ($per)"
windows=$((pairs / per))
for tool in curl fastq-dump; do
	command -v "$tool" >/dev/null 2>&1 || die "$tool not found on PATH"
done

report="$out.ena.tsv"
curl -fsS --retry 5 --retry-all-errors \
	"https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$acc&result=read_run&fields=run_accession,read_count,submitted_format&format=tsv" -o "$report" ||
	die "ENA file report for $acc failed"
spots="$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i } NR == 2 { print $c["read_count"] }' "$report")"
[[ "$spots" =~ ^[0-9]+$ ]] && ((spots >= pairs)) || die "$acc: $spots spots at ENA"
sra="$(srapath "$acc" 2>/dev/null | head -n 1 || true)"

# probe SPOT: the number of pairs among spots SPOT to SPOT + 9.
probe() {
	local d="$out.probe" try
	for try in $(seq 1 20); do
		rm -rf "$d"
		if fastq-dump --split-3 -N "$1" -X $(($1 + 9)) -O "$d" "$acc" >/dev/null 2>&1; then
			if [[ -s "$d/${acc}_1.fastq" ]]; then
				echo $(($(wc -l <"$d/${acc}_1.fastq") / 4))
			else
				echo 0
			fi
			rm -rf "$d"
			return 0
		fi
		sleep $((try > 5 ? 15 : try * 3))
	done
	die "spots $1-$(($1 + 9)) of $acc failed 20 times"
}
echo "Finding where the pairs of $acc's $spots spots end ..."
(($(probe 1) > 0)) || die "$acc: its first spots are not pairs"
if (($(probe $((spots - 9))) > 0)); then
	paired=$spots
else
	lo=1 hi=$((spots - 9))
	tol=$((spots / (10 * windows) > 10 ? spots / (10 * windows) : 10))
	while ((hi - lo > tol)); do
		m=$(((lo + hi) / 2))
		if (($(probe "$m") > 0)); then lo=$m; else hi=$m; fi
	done
	paired=$((lo + 9))
fi
((paired >= pairs)) || die "$acc: only $paired paired spots"
{
	printf 'key\tvalue\n'
	printf 'spots\t%s\n' "$spots"
	printf 'paired_spots\t%s\n' "$paired"
	printf 'sra\t%s\n' "${sra:-unknown}"
	printf 'fastq_dump\t%s\n' "$(fastq-dump --version 2>&1 | grep -Eo '[0-9]+\.[0-9]+\.[0-9]+' | head -n 1)"
	printf 'windows\t%s\n' "$windows"
	printf 'pairs_per_window\t%s\n' "$per"
} >"$out.sra.tsv"

tmp="$out.windows"
mkdir -p "$tmp"
awk -v w="$windows" -v n="$paired" 'BEGIN { for (i = 0; i < w; i++) printf "%d\t%d\n", i, 1 + int((i + 0.5) * n / w) }' >"$tmp/list.new"
if [[ -f "$tmp/list.tsv" ]] && cmp -s "$tmp/list.new" "$tmp/list.tsv" && [[ "$(cat "$tmp/per" 2>/dev/null)" == "$per" ]]; then
	echo "Resuming: $(ls "$tmp" | grep -c '^w[0-9]*\.tsv$') windows read already"
else
	rm -rf "$tmp"/w*
fi
mv "$tmp/list.new" "$tmp/list.tsv"
echo "$per" >"$tmp/per"
echo "Sampling $pairs pairs of $acc from $windows windows of its $paired paired SRA spots ($jobs at a time) ..."
while IFS=$'\t' read -r i first; do
	[[ -f "$tmp/w$i.tsv" ]] && continue
	printf '%s\0%s\0%s\0%s\0%s\0%s\0' --window "$acc" "$per" "$spots" "$first" "$tmp/w$i"
done <"$tmp/list.tsv" | xargs -0 -n 6 -P "$jobs" "$0"

rm -f "$out"_1.fastq "$out"_2.fastq
printf 'window\tfirst_spot\tlast_spot\ttries\tpairs\tsingle_reads\n' >"$out.sampling.tsv"
for ((i = 0; i < windows; i++)); do
	[[ -f "$tmp/w$i.tsv" ]] || die "window $i was not read"
	cat "$tmp/w${i}_1.fastq" >>"$out"_1.fastq
	cat "$tmp/w${i}_2.fastq" >>"$out"_2.fastq
	printf '%s\t%s\n' "$i" "$(cat "$tmp/w$i.tsv")" >>"$out.sampling.tsv"
done
rm -rf "$tmp"
[[ "$(wc -l <"$out"_1.fastq | tr -d ' ')" -eq $((4 * pairs)) ]] || die "${out}_1.fastq does not hold $pairs reads"
echo "Wrote ${out}_1.fastq, ${out}_2.fastq and $out.sampling.tsv"
