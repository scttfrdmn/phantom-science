#!/usr/bin/env bash
# Library GC bias (#36): measure the fragment GC of real Illumina read pairs
# (NovaSeq 6000 unless INSTRUMENT says otherwise) against reads generated
# without the bias, fit each profile's GCBias (internal/genomics/illumina)
# and (closed loop) measure reads generated with it the same way.
#
# Usage:
#   scripts/acceptance/illumina_gcbias.sh REFERENCE.fa
#
# REFERENCE is hg38 primary chromosomes (chr1-22, X, Y), uncompressed FASTA
# with a .fai index (illumina_heldout.sh shows how to make it from UCSC
# hg38.fa.gz). Method (illumina_stats.py gc): the fragment of a proper pair
# (MAPQ >= 30) is the reference between its two outer ends, and its GC the
# share of G+C among its bases, to a whole percent. Reads generated from
# REFERENCE with the profile's insert sizes and without the bias are
# aligned and measured the same way: their fragments are uniform over the
# reference, and mappability and the filter act on both alike, so the
# ratio of the two GC distributions is the library's bias. Steps:
#   1. the first PAIRS read pairs of each run of RUNS (binned qualities
#      checked, as in illumina_heldout.sh) are streamed from ENA, aligned
#      with minimap2 -ax sr and measured into RESULTS/sets/RUN;
#   2. for each profile of PROFILES, PAIRS pairs generated without the bias
#      (illumina.gc_bias none, seed SEED) are measured into
#      RESULTS/sets/nobias-PROFILE;
#   3. fit_gc.py fits each profile's bias to its runs (several runs: their
#      fragments together, equal numbers of pairs each) over its nobias set
#      and writes GO_OUT and RESULTS/gc_fit.tsv;
#   4. the closed loop: phantom-science is built with the new GO_OUT, and
#      PAIRS pairs generated with each profile's bias (seed SEED) are
#      measured into RESULTS/sets/generated-PROFILE;
#   5. each run no profile is fitted to is generated again at its own read
#      length and insert sizes (lognormal, the mean and SD of its measured
#      fragments), without the bias (matched-RUN-nobias) and with each
#      HELDOUT_PROFILES profile's (matched-RUN-PROFILE): the GC spread of
#      fragments depends on their length, so only these compare the bias
#      itself with a run it was not fitted to;
#   6. fit_gc.py compare writes RESULTS/gc_compare.tsv (each set's mean and
#      SD of fragment GC and its distance to every run: total variation of
#      the GC distributions), RESULTS/gc_spread.tsv (each profile without
#      and with the bias against its own runs and, at the profile's insert
#      sizes, the runs it was not fitted to, and real runs against each
#      other) and RESULTS/gc_heldout.tsv (step 5); RESULTS/runs.tsv (ENA
#      metadata, md5 of the streamed reads) and RESULTS/run.tsv;
#   7. GO_OUT is written again with the biases of the SHIP profiles only;
#      gc_fit.tsv records every fit and whether it is shipped;
#   8. cmd/run_e2e_tests (the classifiers of illumina_heldout.sh) on each
#      shipped single-run profile against its run, with the shipped model:
#      RESULTS/classifiers (the reports) and RESULTS/classifier_own_run.tsv
#      (each accuracy against the committed one of illumina_heldout.sh,
#      generated without the bias);
#   9. fit_gc.py reads: the GC and CpG observed/expected of read 1 of each
#      run and of each profile's nobias and generated sets, in
#      RESULTS/read_cpg.tsv.
#
# Environment (defaults in brackets):
#   RUNS     ["DRR276626 DRR394916 ERR15600747 DRR260182 SRR30646135
#            ERR12737258"]
#   PROFILES ["novaseq6000-pooled=DRR394916+DRR276626+ERR15600747
#            novaseq6000-drr394916=DRR394916 novaseq6000-drr276626=DRR276626
#            novaseq6000-err15600747=ERR15600747"]: each profile and the
#            runs it is fitted to; the other runs of RUNS are held out
#   HELDOUT_PROFILES [novaseq6000-pooled]: the profiles whose bias step 5
#            applies to the held-out runs
#   SHIP     ["novaseq6000-drr394916 novaseq6000-drr276626
#            novaseq6000-err15600747"]: the profiles whose fitted bias goes
#            into GO_OUT. Not novaseq6000-pooled: at the held-out runs' own
#            insert sizes its bias brought one of three closer and two
#            further (gc_heldout.tsv, 2026-12-04); a run profile's bias
#            reproduces its own run (gc_spread.tsv)
#   PAIRS    [200000]  THREADS [8]  SEED [1]
#   INSTRUMENT [Illumina NovaSeq 6000]  MAX_BINS [8]
#   RESULTS  [scripts/acceptance/calibrate/illumina/results/gcbias]
#   GO_OUT   [internal/genomics/illumina/profile_gc.go]
#   MMI      [WORK/reference.mmi, built with minimap2 -x sr -d]
#   WORK     [a new temporary directory, removed at exit unless KEEP_WORK=1;
#            reads and the index already in WORK are reused]
# Run from the repository root. Needs go, curl, gzip, minimap2, samtools and
# python3 (standard library only). The reads are about 70 MB per read file;
# the index 9 GB.
set -euo pipefail

die() { echo "illumina_gcbias.sh: $*" >&2; exit 1; }

[[ $# -eq 1 ]] || die "usage: $0 REFERENCE.fa"
ref="$1"
[[ -s "$ref" ]] || die "reference $ref not found"
[[ -s "$ref.fai" ]] || samtools faidx "$ref"
for tool in go curl gzip minimap2 samtools python3; do
	command -v "$tool" >/dev/null 2>&1 || die "$tool not found on PATH"
done
[[ -f go.mod ]] || die "run from the repository root"
instrument="${INSTRUMENT:-Illumina NovaSeq 6000}"
max_bins="${MAX_BINS:-8}"
read -r -a runs <<<"${RUNS:-DRR276626 DRR394916 ERR15600747 DRR260182 SRR30646135 ERR12737258}"
read -r -a profiles <<<"${PROFILES:-novaseq6000-pooled=DRR394916+DRR276626+ERR15600747 novaseq6000-drr394916=DRR394916 novaseq6000-drr276626=DRR276626 novaseq6000-err15600747=ERR15600747}"
read -r -a heldout_profiles <<<"${HELDOUT_PROFILES:-novaseq6000-pooled}"
read -r -a ship <<<"${SHIP-novaseq6000-drr394916 novaseq6000-drr276626 novaseq6000-err15600747}"
pairs="${PAIRS:-200000}"
threads="${THREADS:-8}"
seed="${SEED:-1}"
results="${RESULTS:-scripts/acceptance/calibrate/illumina/results/gcbias}"
go_out="${GO_OUT:-internal/genomics/illumina/profile_gc.go}"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
stats="$here/calibrate/illumina/illumina_stats.py"
fit="$here/calibrate/illumina/fit_gc.py"
for pr in "${profiles[@]}"; do
	[[ "$pr" == *=* ]] || die "PROFILES entry $pr is not PROFILE=RUN[+RUN...]"
	IFS=+ read -r -a own <<<"${pr#*=}"
	for r in "${own[@]}"; do
		[[ " ${runs[*]} " == *" $r "* ]] || die "run $r of profile $pr is not in RUNS"
	done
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
# measure NAME R1 R2: align and measure fragment GC into RESULTS/sets/NAME.
measure() {
	echo "Measuring $1 ..."
	mkdir -p "$results/sets/$1"
	minimap2 -ax sr -t "$threads" "$mmi" "$2" "$3" 2>"$work/$1.minimap2.log" |
		python3 -I "$stats" gc "$results/sets/$1" "$ref"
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

# simulate NAME PROFILE BIAS [RUN]: generate PAIRS pairs with PROFILE,
# gc_bias BIAS, and measure them. The read length is that of the profile's
# first run, the insert sizes the profile's; with RUN, the read length is
# RUN's and the inserts are lognormal with the mean and SD of RUN's
# measured fragments.
simulate() {
	local name=$1 p=$2 bias=$3 run=${4:-} len out inserts="" m sd
	if [[ -z "$run" ]]; then
		run="$(sed -n "s/^$p=\([^+]*\).*/\1/p" <<<"$(printf '%s\n' "${profiles[@]}")")"
	else
		m="$(awk -F'\t' '$1 == "mean_length" { print $2 }' "$results/sets/$run/gc_summary.tsv")"
		sd="$(awk -F'\t' '$1 == "sd_length" { print $2 }' "$results/sets/$run/gc_summary.tsv")"
		inserts=",\"illumina\":{\"insert_size\":{\"dist\":\"lognormal\",\"mean\":$m,\"sd\":$sd}}"
	fi
	len="$(awk 'NR == 2 { print length($0) }' "$work/reads/${run}_1.fastq")"
	out="$work/gen/$name"
	rm -rf "$out"
	mkdir -p "$out"
	printf '{"sample_name":"gen","lane":1,"read_length":%s,"reads_per_batch":%s,"total_batches":1,"paired_end":true%s}\n' "$len" "$pairs" "$inserts" >"$out/config.json"
	echo "Generating $pairs pairs with $p (gc_bias $bias${4:+, inserts of $4}) ..."
	"$work/phantom-science" generate --config "$out/config.json" --reference "$ref" --illumina-profile "$p" \
		--illumina-gc-bias "$bias" --seed "$seed" --output "$out/fastq" >"$out/generate.log" 2>&1 ||
		die "generate $p failed; see $out/generate.log"
	measure "$name" "$out/fastq/gen_S1_L001_R1_001.fastq" "$out/fastq/gen_S1_L001_R2_001.fastq"
	printf '%s\t\t\tgenerated, %s, gc_bias %s%s (seed %s)\t\t%s\t%s\t%s\t%s\n' "$name" "$p" "$bias" "${4:+, inserts of $4}" "$seed" "$len" "$pairs" \
		"$(md5of "$out/fastq/gen_S1_L001_R1_001.fastq")" "$(md5of "$out/fastq/gen_S1_L001_R2_001.fastq")" >>"$results/runs.tsv"
}
build() {
	echo "Building phantom-science ..."
	CGO_ENABLED=0 go build -o "$work/phantom-science" .
}

# 2. Without the bias.
build
fits=()
for pr in "${profiles[@]}"; do
	p="${pr%%=*}"
	simulate "nobias-$p" "$p" none
	fits+=("$p=${pr#*=}:nobias-$p")
done

# 3. Fit.
python3 -I "$fit" fit "$results" "$go_out" "${fits[@]}"
gofmt -w "$go_out"

# 4. Closed loop.
build
for pr in "${profiles[@]}"; do
	simulate "generated-${pr%%=*}" "${pr%%=*}" profile
done

# 5. The runs no profile is fitted to, at their own read length and insert
# sizes: without the bias and with that of each of HELDOUT_PROFILES.
for acc in "${runs[@]}"; do
	[[ "+$(IFS=+; echo "${profiles[*]#*=}")+" == *"+$acc+"* ]] && continue
	simulate "matched-$acc-nobias" "${heldout_profiles[0]}" none "$acc"
	for p in "${heldout_profiles[@]}"; do
		simulate "matched-$acc-$p" "$p" profile "$acc"
	done
done

# 6. Comparison.
python3 -I "$fit" compare "$results" "${runs[*]}" "${heldout_profiles[*]}" "${profiles[@]}"

# 7. GO_OUT with the biases of SHIP only.
python3 -I "$fit" fit "$results" "$go_out" "${fits[@]}" "ship=$(IFS=,; echo "${ship[*]}")"
gofmt -w "$go_out"

# 8. Classifiers: each shipped profile of one run against that run, with
# the shipped model (illumina_heldout.sh's harness call), compared with
# the committed results of illumina_heldout.sh, made without the bias.
echo "Building run_e2e_tests ..."
CGO_ENABLED=0 go build -o "$work/run_e2e_tests" ./cmd/run_e2e_tests
mkdir -p "$results/classifiers"
reports=()
for pr in "${profiles[@]}"; do
	p="${pr%%=*}"
	acc="${pr#*=}"
	[[ " ${ship[*]} " == *" $p "* && "$acc" != *+* ]] || continue
	echo "run_e2e_tests: $p on $acc ..."
	"$work/run_e2e_tests" -platforms novaseq -reads "$pairs" -seed "$seed" -benchmark=false \
		-reference "$ref" -output "$work/e2e/${p}_$acc" -illumina-profile "$p" -authenticity=false \
		-real-fastq "$work/reads/${acc}_1.fastq" -real-fastq2 "$work/reads/${acc}_2.fastq" \
		>"$results/classifiers/run_e2e_tests_${p}_$acc.txt" 2>"$work/e2e/${p}_$acc.log" ||
		die "run_e2e_tests $p on $acc failed; see $work/e2e/${p}_$acc.log"
	reports+=("$p@$acc=$work/e2e/${p}_$acc/e2e_results.json")
done
python3 -I "$fit" classifiers "$results" "$here/calibrate/illumina/results/heldout/classifier_matrix.tsv" "${reports[@]}"

# 9. Read GC and CpG.
sets=()
for acc in "${runs[@]}"; do
	sets+=("$acc=$work/reads/${acc}_1.fastq")
done
for pr in "${profiles[@]}"; do
	for s in nobias generated; do
		sets+=("$s-${pr%%=*}=$work/gen/$s-${pr%%=*}/fastq/gen_S1_L001_R1_001.fastq")
	done
done
python3 -I "$fit" reads "$results" "${sets[@]}"
{
	printf 'key\tvalue\n'
	printf 'date\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
	printf 'git\t%s\n' "$(git rev-parse HEAD)$(git diff --quiet || echo '+dirty')"
	printf 'go\t%s\n' "$(go env GOVERSION)"
	printf 'minimap2\t%s\n' "$(minimap2 --version)"
	printf 'reference\t%s (%s contigs)\n' "$(basename "$ref")" "$(wc -l <"$ref.fai" | tr -d ' ')"
	printf 'pairs\t%s\nseed\t%s\n' "$pairs" "$seed"
} >"$results/run.tsv"
echo "Results in $results"
