#!/usr/bin/env bash
# Read names (#46): the run identity, tiles and cluster positions in the
# read names of real NovaSeq 6000 runs, and the well lattice of the
# positions, which generate's read names use.
#
# Usage:
#   scripts/acceptance/illumina_names.sh
#
# Steps:
#   1. the first READS reads of read 1 of each run of RUNS are streamed
#      from ENA and measured (illumina_stats.py names) into
#      RESULTS/sets/RUN; a run whose FASTQ has lost its Illumina names (as
#      DRR394916's has) is listed in RESULTS/skipped.tsv;
#   2. fit_names.py fit: the union of the runs' x and y positions, written
#      as internal/genomics/illumina/profile_names.go, and
#      RESULTS/names_runs.tsv (per run, its identity, tiles, reads per
#      tile and lattice checks); RESULTS/run.tsv.
#
# Environment (defaults in brackets):
#   RUNS     ["DRR276626 DRR394916 ERR15600747 DRR260182 SRR30646135
#            ERR12737258"]
#   READS    [200000]
#   RESULTS  [scripts/acceptance/calibrate/illumina/results/names]
#   GO_FILE  [internal/genomics/illumina/profile_names.go]
#   WORK     [a new temporary directory, removed at exit unless KEEP_WORK=1;
#            reads already in WORK/reads (RUN_1.fastq) are reused]
# Run from the repository root. Needs curl, gzip and python3 (standard
# library only). The reads are about 70 MB per run.

set -euo pipefail

die() { echo "illumina_names.sh: $*" >&2; exit 1; }

[[ $# -eq 0 ]] || die "usage: $0 (no arguments)"
for tool in curl gzip python3; do
	command -v "$tool" >/dev/null 2>&1 || die "$tool not found on PATH"
done
[[ -f go.mod ]] || die "run from the repository root"
read -r -a runs <<<"${RUNS:-DRR276626 DRR394916 ERR15600747 DRR260182 SRR30646135 ERR12737258}"
reads="${READS:-200000}"
results="${RESULTS:-scripts/acceptance/calibrate/illumina/results/names}"
go_file="${GO_FILE:-internal/genomics/illumina/profile_names.go}"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cal="$here/calibrate/illumina"

work="${WORK:-}"
made_work=""
if [[ -z "$work" ]]; then
	work="$(mktemp -d)"
	made_work=1
fi
mkdir -p "$work/reads" "$results/sets"
cleanup() {
	if [[ -n "$made_work" && "${KEEP_WORK:-0}" != 1 ]]; then
		rm -rf "$work"
	fi
}
trap cleanup EXIT

ena_api="https://www.ebi.ac.uk/ena/portal/api/filereport"
lines=$((4 * reads))
named=()
printf 'run\treason\n' >"$results/skipped.tsv"
for acc in "${runs[@]}"; do
	report="$work/reads/$acc.ena.tsv"
	if [[ ! -s "$report" ]]; then
		curl -fsS "$ena_api?accession=$acc&result=read_run&fields=run_accession,instrument_model,fastq_ftp&format=tsv" -o "$report" ||
			die "ENA file report for $acc failed"
	fi
	model="$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i } NR == 2 { print $c["instrument_model"] }' "$report")"
	[[ "$model" == "Illumina NovaSeq 6000" ]] || die "$acc is $model, not Illumina NovaSeq 6000"
	out="$work/reads/${acc}_1.fastq"
	if [[ ! -s "$out" || "$(wc -l <"$out" | tr -d ' ')" -lt "$lines" ]]; then
		url="https://$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i } NR == 2 { print $c["fastq_ftp"] }' "$report" | cut -d';' -f1)"
		# head closes the pipe early; curl and gzip then fail with SIGPIPE,
		# so the line count is the check (three attempts: ENA refuses
		# connections now and then).
		for attempt in 1 2 3; do
			echo "Downloading the first $reads reads of $url (attempt $attempt) ..."
			{ curl -fsS "$url" | gzip -dc 2>/dev/null | head -n "$lines" >"$out"; } || true
			[[ "$(wc -l <"$out" | tr -d ' ')" -eq "$lines" ]] && break
			sleep 30
		done
		[[ "$(wc -l <"$out" | tr -d ' ')" -eq "$lines" ]] || die "download of $url gave fewer than $reads reads"
	fi
	head -n "$lines" "$out" >"$work/$acc.fastq"
	first="$(head -n 1 "$out")"
	if ! awk '{ for (i = 1; i <= NF; i++) { n = split($i, f, ":"); if (n == 7) ok = 1 } } END { exit !ok }' <<<"$first"; then
		printf '%s\tno Illumina read names (%s)\n' "$acc" "$first" >>"$results/skipped.tsv"
		echo "Skipping $acc: its reads have no Illumina names"
		continue
	fi
	echo "Measuring $acc ..."
	python3 -I "$cal/illumina_stats.py" names "$results/sets/$acc" "$work/$acc.fastq"
	named+=("$acc")
done
((${#named[@]} > 0)) || die "no run has Illumina read names"
python3 -I "$cal/fit_names.py" fit "$results" "$go_file" "${named[@]}"
command -v gofmt >/dev/null 2>&1 && gofmt -w "$go_file"
{
	printf 'key\tvalue\n'
	printf 'date\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
	printf 'git\t%s\n' "$(git rev-parse HEAD)$(git diff --quiet || echo '+dirty')"
	printf 'reads\t%s\n' "$reads"
} >"$results/run.tsv"
echo "Results in $results"
