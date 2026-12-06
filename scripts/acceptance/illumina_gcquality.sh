#!/usr/bin/env bash
# GC quality (#36): measure how the low calls of the reads of real Illumina
# runs (NovaSeq 6000 unless INSTRUMENT says otherwise) depend on each read's
# true GC, fit each run profile's GC-dependent read class weights
# (illumina.GCQuality) and (closed loop) measure reads generated with them
# the same way; then the classifiers with and without them.
#
# Usage:
#   scripts/acceptance/illumina_gcquality.sh REFERENCE.fa
#
# REFERENCE is hg38 primary chromosomes (chr1-22, X, Y), uncompressed FASTA
# with a .fai index (illumina_heldout.sh shows how to make it). Method
# (illumina_stats.py gcquality, fit_gcquality.py): reads are aligned with
# minimap2 -ax sr; each read of a proper pair (MAPQ >= 30, insert at least
# the read length) takes its true bases from the reference over its span of
# the fragment, so that the G calls of failing reads and adapter do not
# raise its GC. Per GC bin, the reads without a run of A or T of 8 or more
# give their mean calls below the top value, relative to GC 0.40 to 0.45
# (the alignment keeps the real reads' poor artefacts out, so only the
# curve's shape is compared). Each GC bin tilts the homopolymer effect's
# class weights of such reads (HP_RESULTS/homopolymer_fit.tsv) toward the
# poorer classes. Reads generated without the effect are aligned and
# measured the same way, so the alignment filters and the classes' context
# factors act on both alike; the fit is by indirect inference. Steps:
#   1. the first PAIRS read pairs of each run of RUNS (binned qualities
#      checked, as in illumina_heldout.sh) are streamed from ENA, aligned and
#      measured into RESULTS/sets/RUN;
#   2. phantom-science generates PAIRS pairs from REFERENCE with each
#      profile of PROFILES without the effect (illumina.gc_quality none,
#      RESULTS/sets/nobias-PROFILE), seed SEED, aligned and measured the
#      same way;
#   3. fit_gcquality.py fit fits each profile to its run(s) (several runs:
#      the mean of their curves) and writes GO_OUT and
#      RESULTS/gcquality_fit.tsv;
#   4. REFINE times: phantom-science is built with GO_OUT, generates with
#      each profile (RESULTS/sets/generated-PROFILE) and fit_gcquality.py
#      refine corrects the fit by what the generated reads show;
#   5. the closed loop: generated-PROFILE with the final fit, and
#      fit_gcquality.py compare with the runs no profile was fitted to
#      (RESULTS/gcquality_compare.tsv, each set's mean low calls by GC bin;
#      RESULTS/gcquality_reads_compare.tsv, mean Q, low calls per read and
#      the mates' coupling);
#   6. cmd/run_e2e_tests (the classifiers of illumina_heldout.sh) on each
#      profile against each of its runs, and novaseq6000-pooled (when in
#      PROFILES) against the runs no profile was fitted to, without and
#      with the effect: RESULTS/classifiers (the reports) and
#      RESULTS/classifier_gcquality.tsv; RESULTS/runs.tsv (ENA metadata,
#      md5 of the reads) and RESULTS/run.tsv.
#
# Environment (defaults in brackets):
#   RUNS     ["DRR276626 DRR394916 ERR15600747 DRR260182 SRR30646135
#            ERR12737258"]: the runs of PROFILES and the never-fitted runs
#   PROFILES ["novaseq6000-pooled=DRR394916+DRR276626+ERR15600747
#            novaseq6000-drr394916=DRR394916
#            novaseq6000-drr276626=DRR276626
#            novaseq6000-err15600747=ERR15600747"]: each profile and its
#            run(s)
#   PAIRS    [200000]  SEED [1]  REFINE [3]  THREADS [8]
#   INSTRUMENT [Illumina NovaSeq 6000]  MAX_BINS [8]
#   RESULTS  [scripts/acceptance/calibrate/illumina/results/gcquality]
#   HP_RESULTS [scripts/acceptance/calibrate/illumina/results/homopolymer]:
#            the homopolymer effect's classes (illumina_homopolymer.sh)
#   GO_OUT   [internal/genomics/illumina/profile_gcquality.go]
#   MMI      [WORK/reference.mmi, built with minimap2 -x sr -d]
#   WORK     [a new temporary directory, removed at exit unless KEEP_WORK=1;
#            reads and the index already in WORK are reused]
# Run from the repository root. Needs go, curl, gzip, minimap2 and python3
# (standard library only). The reads are about 70 MB per read file; the
# index 9 GB (minimap2 takes about 11 GB of memory).

set -euo pipefail

die() { echo "illumina_gcquality.sh: $*" >&2; exit 1; }

[[ $# -eq 1 ]] || die "usage: $0 REFERENCE.fa"
ref="$1"
[[ -s "$ref" ]] || die "reference $ref not found"
[[ -s "$ref.fai" ]] || die "reference index $ref.fai not found (samtools faidx $ref)"
for tool in go curl gzip minimap2 python3; do
	command -v "$tool" >/dev/null 2>&1 || die "$tool not found on PATH"
done
[[ -f go.mod ]] || die "run from the repository root"
instrument="${INSTRUMENT:-Illumina NovaSeq 6000}"
max_bins="${MAX_BINS:-8}"
read -r -a runs <<<"${RUNS:-DRR276626 DRR394916 ERR15600747 DRR260182 SRR30646135 ERR12737258}"
read -r -a profiles <<<"${PROFILES:-novaseq6000-pooled=DRR394916+DRR276626+ERR15600747 novaseq6000-drr394916=DRR394916 novaseq6000-drr276626=DRR276626 novaseq6000-err15600747=ERR15600747}"
pairs="${PAIRS:-200000}"
seed="${SEED:-1}"
refine="${REFINE:-3}"
threads="${THREADS:-8}"
results="${RESULTS:-scripts/acceptance/calibrate/illumina/results/gcquality}"
hp_results="${HP_RESULTS:-scripts/acceptance/calibrate/illumina/results/homopolymer}"
go_out="${GO_OUT:-internal/genomics/illumina/profile_gcquality.go}"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cal="$here/calibrate/illumina"
stats="$cal/illumina_stats.py"
fit="$cal/fit_gcquality.py"
[[ -s "$hp_results/homopolymer_fit.tsv" ]] || die "$hp_results/homopolymer_fit.tsv not found (illumina_homopolymer.sh)"
for pr in "${profiles[@]}"; do
	[[ "$pr" == *=* ]] || die "PROFILES entry $pr is not PROFILE=RUN[+RUN...]"
	IFS=+ read -r -a own <<<"${pr#*=}"
	for acc in "${own[@]}"; do
		[[ " ${runs[*]} " == *" $acc "* ]] || die "run $acc of profile ${pr%%=*} is not in RUNS"
	done
done
own_runs="+$(IFS=+; echo "${profiles[*]#*=}")+"

# fit_of PROFILE: the profile's read classes (fit_illumina.py's fit.tsv;
# the measurement takes its lower bins and head).
fit_of() {
	case "$1" in
	novaseq6000-drr276626) echo "$cal/results/fit.tsv" ;;
	novaseq6000-pooled) echo "$cal/results/profiles/pooled/fit.tsv" ;;
	novaseq6000-*) echo "$cal/results/profiles/$(tr '[:lower:]' '[:upper:]' <<<"${1#novaseq6000-}")/fit.tsv" ;;
	*) die "no read classes for profile $1" ;;
	esac
}
# profile_of RUN: the profile fitted to RUN alone, else novaseq6000-pooled.
profile_of() {
	local pr
	for pr in "${profiles[@]}"; do
		[[ "${pr#*=}" == "$1" ]] && { echo "${pr%%=*}"; return; }
	done
	echo novaseq6000-pooled
}
for pr in "${profiles[@]}"; do
	[[ -s "$(fit_of "${pr%%=*}")" ]] || die "$(fit_of "${pr%%=*}") not found"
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

mmi="${MMI:-$work/reference.mmi}"
if [[ ! -s "$mmi" ]]; then
	echo "Indexing $ref for minimap2 -x sr ..."
	minimap2 -x sr -d "$mmi" "$ref" 2>"$work/minimap2-index.log"
fi

md5of() {
	if command -v md5sum >/dev/null 2>&1; then
		md5sum "$1" | cut -d' ' -f1
	else
		md5 -q "$1"
	fi
}
# measure NAME R1 R2 PROFILE: align and measure the GC quality tables into
# RESULTS/sets/NAME with PROFILE's bins.
measure() {
	echo "Measuring $1 ..."
	mkdir -p "$results/sets/$1"
	minimap2 -ax sr -t "$threads" "$mmi" "$2" "$3" 2>"$work/$1.minimap2.log" |
		python3 -I "$stats" gcquality "$results/sets/$1" "$ref" "$(fit_of "$4")"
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
	measure "$acc" "$work/reads/${acc}_1.fastq" "$work/reads/${acc}_2.fastq" "$(profile_of "$acc")"
done

build() {
	echo "Building phantom-science ..."
	CGO_ENABLED=0 go build -o "$work/phantom-science" .
}
# simulate NAME PROFILE MODE: PAIRS pairs from REFERENCE with PROFILE
# at its (first) run's read length and GC quality MODE, measured into
# RESULTS/sets/NAME.
simulate() {
	local pr run len out
	pr="$(printf '%s\n' "${profiles[@]}" | grep "^$2=")"
	run="${pr#*=}"
	run="${run%%+*}"
	len="$(awk 'NR == 2 { print length($0) }' "$work/reads/${run}_1.fastq")"
	out="$work/gen/$1"
	rm -rf "$out"
	mkdir -p "$out"
	printf '{"sample_name":"gen","lane":1,"read_length":%s,"reads_per_batch":%s,"total_batches":1,"paired_end":true}\n' "$len" "$pairs" >"$out/config.json"
	echo "Generating $pairs pairs with $2 (GC quality $3) ..."
	"$work/phantom-science" generate --config "$out/config.json" --reference "$ref" --illumina-profile "$2" \
		--illumina-gc-quality "$3" --seed "$seed" --output "$out/fastq" >"$out/generate.log" 2>&1 ||
		die "generate $2 failed; see $out/generate.log"
	measure "$1" "$out/fastq/gen_S1_L001_R1_001.fastq" "$out/fastq/gen_S1_L001_R2_001.fastq" "$2"
}
record() {
	local out="$work/gen/$1"
	printf '%s\t\t\tgenerated, %s, GC quality %s (seed %s)\t\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$seed" \
		"$(awk 'NR == 2 { print length($0) }' "$out/fastq/gen_S1_L001_R1_001.fastq")" "$pairs" \
		"$(md5of "$out/fastq/gen_S1_L001_R1_001.fastq")" "$(md5of "$out/fastq/gen_S1_L001_R2_001.fastq")" >>"$results/runs.tsv"
}

# 2. Without the GC quality effect.
build
for pr in "${profiles[@]}"; do
	simulate "nobias-${pr%%=*}" "${pr%%=*}" none
	record "nobias-${pr%%=*}" "${pr%%=*}" none
done

# 3. Fit.
python3 -I "$fit" fit "$results" "$hp_results" "$go_out" "${profiles[@]}"
gofmt -w "$go_out"

# 4. Refine.
for ((i = 1; i <= refine; i++)); do
	build
	for pr in "${profiles[@]}"; do
		simulate "generated-${pr%%=*}" "${pr%%=*}" profile
	done
	python3 -I "$fit" refine "$results" "$hp_results" "$go_out" "${profiles[@]}"
	gofmt -w "$go_out"
done

# 5. Closed loop.
build
for pr in "${profiles[@]}"; do
	simulate "generated-${pr%%=*}" "${pr%%=*}" profile
	record "generated-${pr%%=*}" "${pr%%=*}" profile
done
heldout=()
for acc in "${runs[@]}"; do
	[[ "$own_runs" == *"+$acc+"* ]] || heldout+=("$acc")
done
python3 -I "$fit" compare "$results" "$(IFS=,; echo "${heldout[*]}")" "${profiles[@]}"

# 6. Classifiers without and with the GC quality effect.
echo "Building run_e2e_tests ..."
CGO_ENABLED=0 go build -o "$work/run_e2e_tests" ./cmd/run_e2e_tests
mkdir -p "$results/classifiers"
reports=()
# classify PROFILE RUN: run_e2e_tests without and with the GC quality effect.
classify() {
	local mode name
	for mode in none profile; do
		name="${1}_${2}_$mode"
		echo "run_e2e_tests: $1 on $2 (GC quality $mode) ..."
		"$work/run_e2e_tests" -platforms novaseq -reads "$pairs" -seed "$seed" -benchmark=false \
			-reference "$ref" -output "$work/e2e/$name" -illumina-profile "$1" -illumina-gc-quality "$mode" -authenticity=false \
			-real-fastq "$work/reads/${2}_1.fastq" -real-fastq2 "$work/reads/${2}_2.fastq" \
			>"$results/classifiers/run_e2e_tests_$name.txt" 2>"$work/e2e/$name.log" ||
			die "run_e2e_tests $1 on $2 failed; see $work/e2e/$name.log"
	done
	reports+=("$1@$2=$work/e2e/${1}_${2}_none/e2e_results.json,$work/e2e/${1}_${2}_profile/e2e_results.json")
}
for pr in "${profiles[@]}"; do
	IFS=+ read -r -a own <<<"${pr#*=}"
	for acc in "${own[@]}"; do
		classify "${pr%%=*}" "$acc"
	done
done
if [[ " ${profiles[*]%%=*} " == *" novaseq6000-pooled "* ]]; then
	for acc in "${runs[@]}"; do
		[[ "$own_runs" == *"+$acc+"* ]] || classify novaseq6000-pooled "$acc"
	done
fi
python3 -I "$fit" classifiers "$results" "$own_runs" "${reports[@]}"
{
	printf 'key\tvalue\n'
	printf 'date\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
	printf 'git\t%s\n' "$(git rev-parse HEAD)$(git diff --quiet || echo '+dirty')"
	printf 'go\t%s\n' "$(go env GOVERSION)"
	printf 'minimap2\t%s\n' "$(minimap2 --version)"
	printf 'reference\t%s (%s contigs)\n' "$(basename "$ref")" "$(wc -l <"$ref.fai" | tr -d ' ')"
	printf 'pairs\t%s\nseed\t%s\nrefine\t%s\n' "$pairs" "$seed" "$refine"
} >"$results/run.tsv"
echo "Results in $results"
