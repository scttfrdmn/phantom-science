#!/usr/bin/env bash
# Read sources (#36 item 5): where the reads of real Illumina runs (NovaSeq
# 6000 unless INSTRUMENT says otherwise) come from, against reads generated
# from two references: the satellite (HSat2/HSat3), telomeric and
# mitochondrial reads, the depth of chrX and chrY, and the 4-mers of the
# other reads; then the classifiers of novaseq6000-pooled generating from
# each reference.
#
# Usage:
#   scripts/acceptance/illumina_sources.sh REFERENCE.fa CHM13.fa
#
# REFERENCE is hg38 primary chromosomes (chr1-22, X, Y), uncompressed FASTA
# with a .fai index (illumina_heldout.sh shows how to make it); CHM13 is
# T2T-CHM13v2.0 (chm13v2.0.fa, uncompressed; from
# https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz),
# whose chrM is the mitochondrial genome the reads are matched against.
# Steps:
#   1. the first PAIRS read pairs of each run of RUNS (binned qualities
#      checked, as in illumina_heldout.sh) are streamed from ENA, aligned
#      to REFERENCE with minimap2 -ax sr and measured (illumina_stats.py
#      sources) into RESULTS/sets/RUN;
#   2. phantom-science generates PAIRS pairs with novaseq6000-pooled, seed
#      SEED, from REFERENCE (RESULTS/sets/generated-grch38) and from CHM13
#      (RESULTS/sets/generated-chm13), aligned to REFERENCE and measured the
#      same way;
#   3. fit_sources.py compare: RESULTS/sources_compare.tsv (per set and
#      mate, the shares of satellite, telomeric and mitochondrial reads, the
#      depth of chrX and chrY relative to the autosomes over
#      generated-grch38's, and the 4-mer distance of the other reads from
#      each generated set) and RESULTS/sources_kmers.tsv;
#   4. cmd/run_e2e_tests (the classifiers of illumina_heldout.sh) of
#      novaseq6000-pooled from each reference against each run:
#      RESULTS/classifiers and RESULTS/classifier_sources.tsv;
#      RESULTS/runs.tsv (ENA metadata, md5 of the reads) and RESULTS/run.tsv.
#
# Environment (defaults in brackets):
#   RUNS     ["DRR276626 DRR394916 ERR15600747 DRR260182 SRR30646135
#            ERR12737258"]
#   PAIRS    [200000]  SEED [1]  THREADS [8]
#   INSTRUMENT [Illumina NovaSeq 6000]  MAX_BINS [8]
#   RESULTS  [scripts/acceptance/calibrate/illumina/results/sources]
#   MMI      [WORK/reference.mmi, built with minimap2 -x sr -d]
#   WORK     [a new temporary directory, removed at exit unless KEEP_WORK=1;
#            reads and the index already in WORK are reused]
# Run from the repository root. Needs go, curl, gzip, minimap2 and python3
# (standard library only). The reads are about 70 MB per read file; the
# index 9 GB (minimap2 takes about 11 GB of memory); generating from CHM13
# takes about 4.5 GB.

set -euo pipefail

die() { echo "illumina_sources.sh: $*" >&2; exit 1; }

[[ $# -eq 2 ]] || die "usage: $0 REFERENCE.fa CHM13.fa"
ref="$1"
chm13="$2"
[[ -s "$ref" ]] || die "reference $ref not found"
[[ -s "$ref.fai" ]] || die "reference index $ref.fai not found (samtools faidx $ref)"
[[ -s "$chm13" ]] || die "CHM13 $chm13 not found"
grep -q '^>chrM' "$chm13" || die "$chm13 has no chrM"
for tool in go curl gzip minimap2 python3; do
	command -v "$tool" >/dev/null 2>&1 || die "$tool not found on PATH"
done
[[ -f go.mod ]] || die "run from the repository root"
instrument="${INSTRUMENT:-Illumina NovaSeq 6000}"
max_bins="${MAX_BINS:-8}"
read -r -a runs <<<"${RUNS:-DRR276626 DRR394916 ERR15600747 DRR260182 SRR30646135 ERR12737258}"
pairs="${PAIRS:-200000}"
seed="${SEED:-1}"
threads="${THREADS:-8}"
results="${RESULTS:-scripts/acceptance/calibrate/illumina/results/sources}"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cal="$here/calibrate/illumina"
stats="$cal/illumina_stats.py"
fit="$cal/fit_sources.py"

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

awk '/^>/ { p = ($1 == ">chrM") } p' "$chm13" >"$work/chrM.fa"

md5of() {
	if command -v md5sum >/dev/null 2>&1; then
		md5sum "$1" | cut -d' ' -f1
	else
		md5 -q "$1"
	fi
}
# measure NAME R1 R2: align and measure the read sources into
# RESULTS/sets/NAME.
measure() {
	echo "Measuring $1 ..."
	mkdir -p "$results/sets/$1"
	minimap2 -ax sr -t "$threads" "$mmi" "$2" "$3" 2>"$work/$1.minimap2.log" |
		python3 -I "$stats" sources "$results/sets/$1" "$work/chrM.fa"
}

# 1. Runs: downloaded (as in illumina_heldout.sh), aligned and measured.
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

# 2. Generated from each reference.
echo "Building phantom-science ..."
CGO_ENABLED=0 go build -o "$work/phantom-science" .
# simulate NAME REFERENCE: PAIRS pairs with novaseq6000-pooled at 151
# cycles, every contig by its length (--sex none; illumina_composition.sh
# measures the sample composition of #48), measured into RESULTS/sets/NAME.
simulate() {
	local out="$work/gen/$1"
	rm -rf "$out"
	mkdir -p "$out"
	printf '{"sample_name":"gen","lane":1,"read_length":151,"reads_per_batch":%s,"total_batches":1,"paired_end":true}\n' "$pairs" >"$out/config.json"
	echo "Generating $pairs pairs from $(basename "$2") ..."
	"$work/phantom-science" generate --config "$out/config.json" --reference "$2" --illumina-profile novaseq6000-pooled \
		--sex none --seed "$seed" --output "$out/fastq" >"$out/generate.log" 2>&1 || die "generate from $2 failed; see $out/generate.log"
	measure "$1" "$out/fastq/gen_S1_L001_R1_001.fastq" "$out/fastq/gen_S1_L001_R2_001.fastq"
	printf '%s\t\t\tgenerated, novaseq6000-pooled, from %s (seed %s)\t\t151\t%s\t%s\t%s\n' "$1" "$(basename "$2")" "$seed" "$pairs" \
		"$(md5of "$out/fastq/gen_S1_L001_R1_001.fastq")" "$(md5of "$out/fastq/gen_S1_L001_R2_001.fastq")" >>"$results/runs.tsv"
}
simulate generated-grch38 "$ref"
simulate generated-chm13 "$chm13"

# 3. Compare.
python3 -I "$fit" compare "$results" "${runs[@]}"

# 4. Classifiers from each reference.
echo "Building run_e2e_tests ..."
CGO_ENABLED=0 go build -o "$work/run_e2e_tests" ./cmd/run_e2e_tests
mkdir -p "$results/classifiers" "$work/e2e"
reports=()
for acc in "${runs[@]}"; do
	for r in grch38 chm13; do
		name="${acc}_$r"
		rf="$ref"
		[[ "$r" == chm13 ]] && rf="$chm13"
		echo "run_e2e_tests: novaseq6000-pooled from $(basename "$rf") on $acc ..."
		"$work/run_e2e_tests" -platforms novaseq -reads "$pairs" -seed "$seed" -benchmark=false \
			-reference "$rf" -output "$work/e2e/$name" -illumina-profile novaseq6000-pooled -authenticity=false \
			-real-fastq "$work/reads/${acc}_1.fastq" -real-fastq2 "$work/reads/${acc}_2.fastq" \
			>"$results/classifiers/run_e2e_tests_$name.txt" 2>"$work/e2e/$name.log" ||
			die "run_e2e_tests from $rf on $acc failed; see $work/e2e/$name.log"
	done
	reports+=("$acc=$work/e2e/${acc}_grch38/e2e_results.json,$work/e2e/${acc}_chm13/e2e_results.json")
done
python3 -I "$fit" classifiers "$results" "${reports[@]}"
{
	printf 'key\tvalue\n'
	printf 'date\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
	printf 'git\t%s\n' "$(git rev-parse HEAD)$(git diff --quiet || echo '+dirty')"
	printf 'go\t%s\n' "$(go env GOVERSION)"
	printf 'minimap2\t%s\n' "$(minimap2 --version)"
	printf 'reference\t%s (%s contigs)\n' "$(basename "$ref")" "$(wc -l <"$ref.fai" | tr -d ' ')"
	printf 'chm13\t%s (%s contigs, sha256 %s)\n' "$(basename "$chm13")" "$(grep -c '^>' "$chm13")" \
		"$(shasum -a 256 "$chm13" | cut -d' ' -f1)"
	printf 'pairs\t%s\nseed\t%s\n' "$pairs" "$seed"
} >"$results/run.tsv"
echo "Results in $results"
