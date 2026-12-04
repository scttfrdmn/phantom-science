#!/usr/bin/env bash
# Adapter read-through and read-2 failures (#36): measure the pairs of real
# Illumina runs (NovaSeq 6000 unless INSTRUMENT says otherwise) whose insert
# is shorter than the read, and those whose read 2 failed, fit each run
# profile's ReadThrough and Read2Failure (internal/genomics/illumina) and
# (closed loop) measure reads generated with them the same way.
#
# Usage:
#   scripts/acceptance/illumina_readthrough.sh REFERENCE.fa
#
# REFERENCE is hg38 primary chromosomes (chr1-22, X, Y), uncompressed FASTA
# with a .fai index (illumina_heldout.sh shows how to make it). Method
# (illumina_stats.py readthrough): a pair is short when both mates continue,
# after the same F bases, the way the run's read-through starts, and read
# 1's first F bases are read 2's last F reverse complemented; no alignment
# is needed. Steps:
#   1. the first PAIRS read pairs of each run of RUNS (binned qualities
#      checked, as in illumina_heldout.sh) are streamed from ENA and
#      measured into RESULTS/sets/RUN;
#   2. fit_readthrough.py fits each profile of PROFILES to its run and
#      writes GO_OUT and RESULTS/readthrough_fit.tsv;
#   3. phantom-science is built with GO_OUT, and PAIRS pairs are generated
#      from REFERENCE with each profile without the read-through and read-2
#      failures (illumina.read_through and read2_failures none:
#      RESULTS/sets/nobias-PROFILE) and with them
#      (RESULTS/sets/generated-PROFILE), seed SEED, and measured;
#   4. fit_readthrough.py compare writes RESULTS/readthrough_compare.tsv;
#      RESULTS/runs.tsv (ENA metadata, md5 of the reads) and RESULTS/run.tsv;
#   5. cmd/run_e2e_tests (the classifiers of illumina_heldout.sh) on each
#      profile against its run, with the fitted model: RESULTS/classifiers
#      (the reports) and RESULTS/classifier_own_run.tsv (fit_gc.py
#      classifiers: each accuracy against the committed one of
#      illumina_heldout.sh, made without the read-through).
#
# Environment (defaults in brackets):
#   RUNS     ["DRR276626 DRR394916 ERR15600747 DRR260182 SRR30646135
#            ERR12737258"]: the never-fitted runs are measured for reference
#   PROFILES ["novaseq6000-drr394916=DRR394916
#            novaseq6000-drr276626=DRR276626
#            novaseq6000-err15600747=ERR15600747"]: each profile and its run.
#            Not novaseq6000-pooled: a read-through is one library's
#            adapters and index, and its runs' libraries differ (TruSeq;
#            Agilent SureSelect QXT)
#   PAIRS    [200000]  THREADS [8]  SEED [1]
#   INSTRUMENT [Illumina NovaSeq 6000]  MAX_BINS [8]
#   RESULTS  [scripts/acceptance/calibrate/illumina/results/readthrough]
#   GO_OUT   [internal/genomics/illumina/profile_readthrough.go]
#   WORK     [a new temporary directory, removed at exit unless KEEP_WORK=1;
#            reads already in WORK are reused]
# Run from the repository root. Needs go, curl, gzip and python3 (standard
# library only). The reads are about 70 MB per read file.
set -euo pipefail

die() { echo "illumina_readthrough.sh: $*" >&2; exit 1; }

[[ $# -eq 1 ]] || die "usage: $0 REFERENCE.fa"
ref="$1"
[[ -s "$ref" ]] || die "reference $ref not found"
[[ -s "$ref.fai" ]] || die "reference index $ref.fai not found (samtools faidx $ref)"
for tool in go curl gzip python3; do
	command -v "$tool" >/dev/null 2>&1 || die "$tool not found on PATH"
done
[[ -f go.mod ]] || die "run from the repository root"
instrument="${INSTRUMENT:-Illumina NovaSeq 6000}"
max_bins="${MAX_BINS:-8}"
read -r -a runs <<<"${RUNS:-DRR276626 DRR394916 ERR15600747 DRR260182 SRR30646135 ERR12737258}"
read -r -a profiles <<<"${PROFILES:-novaseq6000-drr394916=DRR394916 novaseq6000-drr276626=DRR276626 novaseq6000-err15600747=ERR15600747}"
pairs="${PAIRS:-200000}"
seed="${SEED:-1}"
results="${RESULTS:-scripts/acceptance/calibrate/illumina/results/readthrough}"
go_out="${GO_OUT:-internal/genomics/illumina/profile_readthrough.go}"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
stats="$here/calibrate/illumina/illumina_stats.py"
fit="$here/calibrate/illumina/fit_readthrough.py"
for pr in "${profiles[@]}"; do
	[[ "$pr" == *=* && "${pr#*=}" != *+* ]] || die "PROFILES entry $pr is not PROFILE=RUN"
	[[ " ${runs[*]} " == *" ${pr#*=} "* ]] || die "run ${pr#*=} of profile ${pr%%=*} is not in RUNS"
done

work="${WORK:-}"
made_work=""
if [[ -z "$work" ]]; then
	work="$(mktemp -d)"
	made_work=1
fi
mkdir -p "$work/reads" "$work/gen" "$work/e2e" "$results/sets"
cleanup() {
	if [[ -n "$made_work" && "${KEEP_WORK:-0}" != 1 ]]; then
		rm -rf "$work"
	fi
}
trap cleanup EXIT

md5of() {
	if command -v md5sum >/dev/null 2>&1; then
		md5sum "$1" | cut -d' ' -f1
	else
		md5 -q "$1"
	fi
}
# measure NAME R1 R2: measure the read-through into RESULTS/sets/NAME.
measure() {
	echo "Measuring $1 ..."
	python3 -I "$stats" readthrough "$results/sets/$1" "$2" "$3"
}

# 1. Runs.
ena_api="https://www.ebi.ac.uk/ena/portal/api/filereport"
fields="run_accession,instrument_model,library_layout,study_accession,center_name,library_construction_protocol,nominal_length,fastq_ftp"
lines=$((4 * pairs))
# meta FIELD: the value of FIELD in the ENA report $report.
meta() { awk -F'\t' -v k="$1" 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i } NR == 2 { print $c[k] }' "$report"; }
printf 'set\tstudy\tcenter\tlibrary_protocol\tnominal_insert\tread_length\tpairs\tmd5_r1\tmd5_r2\n' >"$results/runs.tsv"
for acc in "${runs[@]}"; do
	report="$work/reads/$acc.ena.tsv"
	if [[ ! -s "$report" ]]; then
		curl -fsS "$ena_api?accession=$acc&result=read_run&fields=$fields&format=tsv" -o "$report" ||
			die "ENA file report for $acc failed"
	fi
	[[ "$(meta instrument_model)" == "$instrument" ]] || die "$acc is $(meta instrument_model), not $instrument"
	[[ "$(meta library_layout)" == PAIRED ]] || die "$acc is not paired"
	urls="$(meta fastq_ftp)"
	[[ "$urls" == *";"* ]] || die "$acc has no paired FASTQ files at ENA"
	for i in 1 2; do
		out="$work/reads/${acc}_$i.fastq"
		if [[ ! -s "$out" || "$(wc -l <"$out" | tr -d ' ')" -ne "$lines" ]]; then
			url="https://$(cut -d';' -f"$i" <<<"$urls")"
			# head closes the pipe early; curl and gzip then fail with
			# SIGPIPE, so the line count is the check (three attempts:
			# ENA refuses connections now and then).
			for attempt in 1 2 3; do
				echo "Downloading the first $pairs reads of $url (attempt $attempt) ..."
				{ curl -fsS "$url" | gzip -dc 2>/dev/null | head -n "$lines" >"$out"; } || true
				[[ "$(wc -l <"$out" | tr -d ' ')" -eq "$lines" ]] && break
				sleep 30
			done
			[[ "$(wc -l <"$out" | tr -d ' ')" -eq "$lines" ]] || die "download of $url gave fewer than $pairs reads"
		fi
		a="$(awk 'NR % 4 == 0 && NR <= 40000' "$out" | fold -w1 | sort -u | tr -d '\n')"
		if [[ "$instrument" == "Illumina NovaSeq 6000" ]]; then
			[[ "$a" =~ ^[#,:F]+$ ]] || die "$acc read $i: quality alphabet '$a' is not NovaSeq binned qualities (#,:F); SRA-Lite?"
		fi
		((${#a} >= 3 && ${#a} <= max_bins)) || die "$acc read $i: quality alphabet '$a' has ${#a} values, not 3 to $max_bins binned values"
	done
	len="$(awk 'NR % 4 == 2 { print length($0) }' "$work/reads/${acc}_1.fastq" | sort -n | uniq | tr '\n' ',' | sed 's/,$//')"
	printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$acc" "$(meta study_accession)" "$(meta center_name)" \
		"$(meta library_construction_protocol)" "$(meta nominal_length)" "$len" "$pairs" \
		"$(md5of "$work/reads/${acc}_1.fastq")" "$(md5of "$work/reads/${acc}_2.fastq")" >>"$results/runs.tsv"
	measure "$acc" "$work/reads/${acc}_1.fastq" "$work/reads/${acc}_2.fastq"
done

# 2. Fit.
python3 -I "$fit" fit "$results" "$go_out" "${profiles[@]}"
gofmt -w "$go_out"

# 3. Without and with the read-through.
echo "Building phantom-science ..."
CGO_ENABLED=0 go build -o "$work/phantom-science" .
for pr in "${profiles[@]}"; do
	p="${pr%%=*}"
	run="${pr#*=}"
	len="$(awk 'NR == 2 { print length($0) }' "$work/reads/${run}_1.fastq")"
	for mode in none profile; do
		name="generated-$p"
		[[ "$mode" == none ]] && name="nobias-$p"
		out="$work/gen/$name"
		rm -rf "$out"
		mkdir -p "$out"
		printf '{"sample_name":"gen","lane":1,"read_length":%s,"reads_per_batch":%s,"total_batches":1,"paired_end":true}\n' "$len" "$pairs" >"$out/config.json"
		echo "Generating $pairs pairs with $p (read_through $mode) ..."
		"$work/phantom-science" generate --config "$out/config.json" --reference "$ref" --illumina-profile "$p" \
			--illumina-read-through "$mode" --illumina-read2-failures "$mode" --seed "$seed" --output "$out/fastq" >"$out/generate.log" 2>&1 ||
			die "generate $p failed; see $out/generate.log"
		measure "$name" "$out/fastq/gen_S1_L001_R1_001.fastq" "$out/fastq/gen_S1_L001_R2_001.fastq"
		printf '%s\t\t\tgenerated, %s, read_through and read2_failures %s (seed %s)\t\t%s\t%s\t%s\t%s\n' "$name" "$p" "$mode" "$seed" "$len" "$pairs" \
			"$(md5of "$out/fastq/gen_S1_L001_R1_001.fastq")" "$(md5of "$out/fastq/gen_S1_L001_R2_001.fastq")" >>"$results/runs.tsv"
	done
done

# 4. Comparison.
python3 -I "$fit" compare "$results" "${profiles[@]}"

# 5. Classifiers: each profile against its run, with the fitted model,
# compared with the committed results of illumina_heldout.sh.
echo "Building run_e2e_tests ..."
CGO_ENABLED=0 go build -o "$work/run_e2e_tests" ./cmd/run_e2e_tests
mkdir -p "$results/classifiers"
reports=()
for pr in "${profiles[@]}"; do
	p="${pr%%=*}"
	acc="${pr#*=}"
	echo "run_e2e_tests: $p on $acc ..."
	"$work/run_e2e_tests" -platforms novaseq -reads "$pairs" -seed "$seed" -benchmark=false \
		-reference "$ref" -output "$work/e2e/${p}_$acc" -illumina-profile "$p" -authenticity=false \
		-real-fastq "$work/reads/${acc}_1.fastq" -real-fastq2 "$work/reads/${acc}_2.fastq" \
		>"$results/classifiers/run_e2e_tests_${p}_$acc.txt" 2>"$work/e2e/${p}_$acc.log" ||
		die "run_e2e_tests $p on $acc failed; see $work/e2e/${p}_$acc.log"
	reports+=("$p@$acc=$work/e2e/${p}_$acc/e2e_results.json")
done
python3 -I "$here/calibrate/illumina/fit_gc.py" classifiers "$results" "$here/calibrate/illumina/results/heldout/classifier_matrix.tsv" "${reports[@]}"
{
	printf 'key\tvalue\n'
	printf 'date\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
	printf 'git\t%s\n' "$(git rev-parse HEAD)$(git diff --quiet || echo '+dirty')"
	printf 'go\t%s\n' "$(go env GOVERSION)"
	printf 'reference\t%s (%s contigs)\n' "$(basename "$ref")" "$(wc -l <"$ref.fai" | tr -d ' ')"
	printf 'pairs\t%s\nseed\t%s\n' "$pairs" "$seed"
} >"$results/run.tsv"
echo "Results in $results"
