#!/usr/bin/env bash
# Held-out validation (#35): measure each Illumina run profile, fitted to
# one run of an instrument (NovaSeq 6000 unless INSTRUMENT says otherwise),
# against its own run, the other profiles' runs and runs of the instrument
# no profile was fitted to, and against the distance between real runs.
#
# Usage:
#   scripts/acceptance/illumina_heldout.sh [REFERENCE.fa]
#
# REFERENCE is hg38 primary chromosomes (chr1-22, X, Y), uncompressed FASTA
# with a .fai index. Without it UCSC hg38.fa.gz is downloaded into WORK and
# the primary chromosomes are extracted with samtools faidx. Steps:
#   1. the first PAIRS read pairs of each run in RUNS are streamed from ENA
#      (SAMPLING=cram: taken from windows of the run's submitted CRAM,
#      illumina_sample_cram.sh, #39; SAMPLING=sra: from windows of its SRA
#      spots, illumina_sample_sra.sh, #43, for runs submitted as BAM; a run
#      submitted as FASTQ, in instrument order, is streamed from ENA either
#      way; the ENA metadata and sampling of each run are recorded); a run
#      of another instrument than INSTRUMENT, or whose
#      first 10,000 quality lines do not have 3 to MAX_BINS values (and on
#      NovaSeq 6000 only '#', ',', ':', 'F'), is rejected (SRA-Lite runs
#      have only '?' and '$'; HiSeq 2000 runs 38 values, MAX_BINS=41);
#   2. cmd/run_e2e_tests -platforms novaseq -reference REFERENCE
#      -illumina-profile P on each run for each profile P, paired
#      (-real-fastq2): real vs real (alternate halves) and real vs the
#      profile's generated reads for read 1, read 2 and pairs; the
#      calibration (null, GC and quality controls, pair set included) for
#      the first profile on its run; each profile's generated reads for its
#      own run are kept (generated-P);
#   3. run_e2e_tests -real-only -real-fastq-b for every pair of runs: real
#      run A vs real run B, the realistic target;
#   4. illumina_stats.py (fastq, structure, and sam on minimap2 -ax sr
#      alignments to REFERENCE) and heldout_compare.py basequal on every run
#      and on every profile's reads;
#   5. heldout_compare.py writes the tables to RESULTS: classifier_matrix,
#      classifier_spread, profile_matrix, profile_matching,
#      calibration_stats, cycle_delta, structure_compare (#36), runs (ENA
#      metadata, alphabet, md5 of the streamed reads) and run.tsv; and for
#      each read set its small tables under RESULTS/sets/NAME.
#
# Environment (defaults in brackets):
#   RUNS     ["DRR276626 DRR394916 ERR15600747 DRR260182 SRR30646135
#            ERR12737258"]; the runs of PROFILES and the held-out runs
#   PROFILES ["novaseq6000-drr276626=DRR276626 novaseq6000-drr394916=DRR394916
#            novaseq6000-err15600747=ERR15600747
#            novaseq6000-pooled=DRR394916+DRR276626+ERR15600747"]: each
#            profile and the run it was fitted to (RUN+RUN+... the runs of
#            a pooled profile, #36, whose generated reads are kept for the
#            first); runs without a profile are held out
#   PAIRS    [200000]  THREADS [8]  SEED [1]
#   INSTRUMENT [Illumina NovaSeq 6000]  MAX_BINS [8]
#   SAMPLING [head: the first PAIRS pairs of the ENA FASTQ], cram or sra
#            (runs submitted as FASTQ: head)
#   LOWQ     [11] the lower bin of the run-length and repeat statistics of
#            calibration_stats.tsv (heldout_compare.py)
#   BINS     [2,11,25,37] the runs' quality values (illumina_stats.py
#            structure)
#   RESULTS [scripts/acceptance/calibrate/illumina/results/heldout]
#   MMI     [WORK/reference.mmi, built with minimap2 -x sr -d]
#   WORK    [a new temporary directory, removed at exit unless KEEP_WORK=1;
#           reads and the index already in WORK are reused]
# Run from the repository root (fastq-dump of NCBI sra-tools too for
# SAMPLING=sra). Needs go, curl, gzip, minimap2, samtools,
# md5 or md5sum, and python3 (standard library only). The downloads are
# about 70 MB per read file (3 GB more for hg38, 9 GB for the index).
set -euo pipefail

die() { echo "illumina_heldout.sh: $*" >&2; exit 1; }

[[ $# -le 1 ]] || die "usage: $0 [REFERENCE.fa]"
for tool in go curl gzip minimap2 samtools python3; do
	command -v "$tool" >/dev/null 2>&1 || die "$tool not found on PATH"
done
[[ -f go.mod ]] || die "run from the repository root"
instrument="${INSTRUMENT:-Illumina NovaSeq 6000}"
max_bins="${MAX_BINS:-8}"
sampling="${SAMPLING:-head}"
[[ "$sampling" == head || "$sampling" == cram || "$sampling" == sra ]] || die "SAMPLING is $sampling, not head, cram or sra"
export LOWQ="${LOWQ:-11}"

read -r -a runs <<<"${RUNS:-DRR276626 DRR394916 ERR15600747 DRR260182 SRR30646135 ERR12737258}"
[[ ${#runs[@]} -ge 2 ]] || die "RUNS needs at least two runs"
read -r -a profiles <<<"${PROFILES:-novaseq6000-drr276626=DRR276626 novaseq6000-drr394916=DRR394916 novaseq6000-err15600747=ERR15600747 novaseq6000-pooled=DRR394916+DRR276626+ERR15600747}"
[[ ${#profiles[@]} -ge 1 ]] || die "PROFILES needs at least one profile"
prof_names=()
for pr in "${profiles[@]}"; do
	[[ "$pr" == *=* ]] || die "PROFILES entry $pr is not PROFILE=RUN"
	IFS=+ read -r -a own_runs <<<"${pr#*=}"
	for r in "${own_runs[@]}"; do
		[[ " ${runs[*]} " == *" $r "* ]] || die "run $r of profile $pr is not in RUNS"
	done
	prof_names+=("${pr%%=*}")
done
prof_list="$(IFS=,; echo "${profiles[*]}")"
pairs="${PAIRS:-200000}"
threads="${THREADS:-8}"
seed="${SEED:-1}"
results="${RESULTS:-scripts/acceptance/calibrate/illumina/results/heldout}"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
stats="$here/calibrate/illumina/illumina_stats.py"
compare="$here/calibrate/illumina/heldout_compare.py"
first_profile="${prof_names[0]}"

work="${WORK:-}"
made_work=""
if [[ -z "$work" ]]; then
	work="$(mktemp -d)"
	made_work=1
fi
mkdir -p "$work/reads" "$work/e2e" "$work/stats" "$results"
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

# Reference.
if [[ $# -eq 1 ]]; then
	ref="$1"
	[[ -s "$ref" ]] || die "reference $ref not found"
	[[ -s "$ref.fai" ]] || samtools faidx "$ref"
else
	ref="$work/hg38.primary.fa"
	if [[ ! -s "$ref.fai" ]]; then
		echo "Downloading UCSC hg38 ..."
		curl -fsS -o "$work/hg38.fa.gz" https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
		gzip -dc "$work/hg38.fa.gz" >"$work/hg38.fa"
		samtools faidx "$work/hg38.fa"
		chroms=()
		for c in $(seq 1 22) X Y; do chroms+=("chr$c"); done
		samtools faidx "$work/hg38.fa" "${chroms[@]}" >"$ref"
		samtools faidx "$ref"
		rm -f "$work/hg38.fa" "$work/hg38.fa.fai" "$work/hg38.fa.gz"
	fi
fi
mmi="${MMI:-$work/reference.mmi}"
if [[ ! -s "$mmi" ]]; then
	echo "Indexing $ref for minimap2 -x sr ..."
	minimap2 -x sr -d "$mmi" "$ref" 2>"$work/minimap2-index.log"
fi

# 1. Reads.
ena_api="https://www.ebi.ac.uk/ena/portal/api/filereport"
fields="run_accession,instrument_model,library_layout,library_strategy,library_source,study_accession,center_name,library_construction_protocol,nominal_length,read_count,base_count,first_public,fastq_ftp,submitted_format"
lines=$((4 * pairs))
# meta FIELD: the value of FIELD in the ENA report $report.
meta() { awk -F'\t' -v k="$1" 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i } NR == 2 { print $c[k] }' "$report"; }
printf 'run\tstudy\tcenter\tinstrument\tlayout\tstrategy\tsource\tlibrary_protocol\tnominal_insert\tread_length\talphabet_r1\talphabet_r2\tpairs\tmd5_r1\tmd5_r2\tsampling\n' >"$results/runs.tsv"
for acc in "${runs[@]}"; do
	report="$work/reads/$acc.ena.tsv"
	curl -fsS "$ena_api?accession=$acc&result=read_run&fields=$fields&format=tsv" -o "$report" ||
		die "ENA file report for $acc failed"
	[[ "$(meta instrument_model)" == "$instrument" ]] || die "$acc is $(meta instrument_model), not $instrument"
	[[ "$(meta library_layout)" == PAIRED ]] || die "$acc is not paired"
	urls="$(meta fastq_ftp)"
	run_sampling="$sampling"
	[[ "$(meta submitted_format)" == FASTQ* ]] && run_sampling=head
	if [[ "$run_sampling" != head ]]; then
		if [[ ! -s "$work/reads/${acc}_1.fastq" || "$(wc -l <"$work/reads/${acc}_1.fastq" | tr -d ' ')" -ne "$lines" ]]; then
			if [[ "$run_sampling" == cram ]]; then
				"$here/illumina_sample_cram.sh" "$acc" "$pairs" "$work/reads/$acc" "$ref"
			else
				"$here/illumina_sample_sra.sh" "$acc" "$pairs" "$work/reads/$acc"
			fi
		fi
		mkdir -p "$results/sampling"
		cp "$work/reads/$acc.sampling.tsv" "$results/sampling/$acc.tsv"
		cp "$work/reads/$acc.$run_sampling.tsv" "$results/sampling/$acc.$run_sampling.tsv"
	else
		[[ "$urls" == *";"* ]] || die "$acc has no paired FASTQ files at ENA"
	fi
	alpha=()
	for i in 1 2; do
		out="$work/reads/${acc}_$i.fastq"
		if [[ "$run_sampling" == head ]] && [[ ! -s "$out" || "$(wc -l <"$out" | tr -d ' ')" -ne "$lines" ]]; then
			url="https://$(cut -d';' -f"$i" <<<"$urls")"
			echo "Downloading the first $pairs reads of $url ..."
			# head closes the pipe early; curl and gzip then fail with
			# SIGPIPE, so the line count below is the check.
			{ curl -fsS "$url" | gzip -dc | head -n "$lines" >"$out"; } || true
			[[ "$(wc -l <"$out" | tr -d ' ')" -eq "$lines" ]] || die "download of $url gave fewer than $pairs reads"
		fi
		a="$(awk 'NR % 4 == 0 && NR <= 40000' "$out" | fold -w1 | sort -u | tr -d '\n')"
		if [[ "$instrument" == "Illumina NovaSeq 6000" ]]; then
			[[ "$a" =~ ^[#,:F]+$ ]] || die "$acc read $i: quality alphabet '$a' is not NovaSeq binned qualities (#,:F); SRA-Lite?"
		fi
		((${#a} >= 3 && ${#a} <= max_bins)) || die "$acc read $i: quality alphabet '$a' has ${#a} values, not 3 to $max_bins values"
		alpha+=("$a")
	done
	len="$(awk 'NR % 4 == 2 { print length($0) }' "$work/reads/${acc}_1.fastq" | sort -n | uniq | tr '\n' ',' | sed 's/,$//')"
	printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$acc" "$(meta study_accession)" "$(meta center_name)" \
		"$(meta instrument_model)" "$(meta library_layout)" "$(meta library_strategy)" "$(meta library_source)" \
		"$(meta library_construction_protocol)" "$(meta nominal_length)" "$len" "${alpha[0]}" "${alpha[1]}" "$pairs" \
		"$(md5of "$work/reads/${acc}_1.fastq")" "$(md5of "$work/reads/${acc}_2.fastq")" "$run_sampling" >>"$results/runs.tsv"
done

# 2-3. Classifiers.
echo "Building run_e2e_tests ..."
CGO_ENABLED=0 go build -o "$work/run_e2e_tests" ./cmd/run_e2e_tests
harness() {
	local name=$1
	shift
	echo "run_e2e_tests: $name ..."
	"$work/run_e2e_tests" -platforms novaseq -reads "$pairs" -seed "$seed" -benchmark=false \
		-reference "$ref" -output "$work/e2e/$name" "$@" >"$work/e2e/$name.txt" 2>"$work/e2e/$name.log" ||
		die "run_e2e_tests $name failed; see $work/e2e/$name.txt"
}
run_args=()
for pr in "${profiles[@]}"; do
	p="${pr%%=*}"
	own="${pr#*=}"
	own="${own%%+*}"
	for acc in "${runs[@]}"; do
		auth=false
		gen=()
		if [[ "$acc" == "$own" ]]; then
			gen=(-write-generated "$work/generated-$p")
			if [[ "$p" == "$first_profile" ]]; then
				auth=true
			fi
		fi
		harness "${p}_$acc" -illumina-profile "$p" -authenticity="$auth" ${gen[@]+"${gen[@]}"} \
			-real-fastq "$work/reads/${acc}_1.fastq" -real-fastq2 "$work/reads/${acc}_2.fastq"
		run_args+=("$p@$acc=$work/e2e/${p}_$acc/e2e_results.json")
	done
done
cross_args=()
for ((i = 0; i < ${#runs[@]}; i++)); do
	for ((j = i + 1; j < ${#runs[@]}; j++)); do
		a="${runs[i]}"
		b="${runs[j]}"
		harness "${a}_vs_$b" -authenticity=false -real-only \
			-real-fastq "$work/reads/${a}_1.fastq" -real-fastq2 "$work/reads/${a}_2.fastq" \
			-real-fastq-b "$work/reads/${b}_1.fastq" -real-fastq2-b "$work/reads/${b}_2.fastq"
		cross_args+=("$a:$b=$work/e2e/${a}_vs_$b/e2e_results.json")
	done
done
for pr in "${profiles[@]}"; do
	p="${pr%%=*}"
	own="${pr#*=}"
	own="${own%%+*}"
	cp "$work/e2e/${p}_$own.txt" "$results/run_e2e_tests_${p}_$own.txt"
done

# 4. Calibration statistics of every run and of every profile's reads.
models=()
for p in "${prof_names[@]}"; do
	mv "$work/generated-$p/illumina_novaseq_6000_1.fastq" "$work/reads/generated-${p}_1.fastq"
	mv "$work/generated-$p/illumina_novaseq_6000_2.fastq" "$work/reads/generated-${p}_2.fastq"
	models+=("generated-$p")
done
for name in "${models[@]}" "${runs[@]}"; do
	echo "Measuring $name ..."
	out="$work/stats/$name"
	mkdir -p "$out"
	python3 -I "$stats" fastq "$out" "$work/reads/${name}_1.fastq" "$work/reads/${name}_2.fastq"
	python3 -I "$compare" basequal "$out" "$work/reads/${name}_1.fastq" "$work/reads/${name}_2.fastq"
	python3 -I "$stats" structure "$out" "$work/reads/${name}_1.fastq" "$work/reads/${name}_2.fastq" "${BINS:-2,11,25,37}"
	minimap2 -ax sr --MD -t "$threads" "$mmi" "$work/reads/${name}_1.fastq" "$work/reads/${name}_2.fastq" 2>"$out/minimap2.log" |
		python3 -I "$stats" sam "$out"
	mkdir -p "$results/sets/$name"
	for f in fastq_summary sam_summary errors_quality cycle_quals run_lengths insert_sizes base_quality pair_coupling structure; do
		cp "$out/$f.tsv" "$results/sets/$name/"
	done
done

# 5. Tables.
python3 -I "$compare" classifiers "$results" "$work/stats" "$prof_list" -- "${run_args[@]}" -- "${cross_args[@]}"
python3 -I "$compare" calibration "$results" "$work/stats" "$prof_list" "${models[@]}" "${runs[@]}"
python3 -I "$compare" structure "$results" "$work/stats" "$prof_list" "${models[@]}" "${runs[@]}"
{
	printf 'key\tvalue\n'
	printf 'runs\t%s\n' "${runs[*]}"
	printf 'profiles\t%s\n' "${profiles[*]}"
	printf 'pairs_per_run\t%s\n' "$pairs"
	printf 'instrument\t%s\n' "$instrument"
	printf 'sampling\t%s\n' "$sampling"
	printf 'seed\t%s\n' "$seed"
	printf 'model_reads\trun_e2e_tests -platforms novaseq -reference -illumina-profile P -real-fastq RUN (paired, the profile'"'"'s quality model and insert sizes), %s pairs; generated-P against the run of P\n' "$pairs"
	printf 'reference\t%s\n' "$(basename "$ref")"
	printf 'reference_sequences\t%s\n' "$(wc -l <"$ref.fai" | tr -d ' ')"
	printf 'aligner\tminimap2 %s (-ax sr --MD)\n' "$(minimap2 --version)"
	printf 'samtools\t%s\n' "$(samtools --version | head -n 1)"
	printf 'go\t%s\n' "$(go version)"
	printf 'commit\t%s\n' "$(git rev-parse --short HEAD 2>/dev/null || echo unknown)"
	printf 'python\t%s\n' "$(python3 --version 2>&1)"
	printf 'date\t%s\n' "$(date -u +%Y-%m-%d)"
} >"$results/run.tsv"

echo "Wrote $results"
column -t -s $'\t' "$results/classifier_spread.tsv"
column -t -s $'\t' "$results/profile_matching.tsv"
