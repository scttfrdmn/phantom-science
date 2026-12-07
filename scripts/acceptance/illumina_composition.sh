#!/usr/bin/env bash
# Sample composition (#48): the depth of chrX and chrY and the share of
# mitochondrial reads of reads generated from GRCh38 as a female and as a
# male sample, against the six NovaSeq 6000 runs of illumina_sources.sh.
#
# Usage:
#   scripts/acceptance/illumina_composition.sh REFERENCE.fa CHRM.fa
#
# REFERENCE is hg38 primary chromosomes (chr1-22, X, Y; no chrM), as for
# illumina_sources.sh, uncompressed with a .fai index; CHRM is the
# mitochondrial genome reads are matched against, as in
# illumina_sources.sh: T2T-CHM13v2.0's chrM (GenBank CP068254.1; from
# https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=CP068254.1&rettype=fasta&retmode=text).
# Steps:
#   1. fit_composition.py fit: the default mtDNA copies per cell from the
#      mitochondrial share of the default profile's three runs
#      (SOURCES/sources_compare.tsv) and REFERENCE's A/C/G/T at their sex
#      (RESULTS/composition_fit.tsv);
#   2. phantom-science generates PAIRS pairs with novaseq6000-pooled, seed
#      SEED, at 151 cycles, as illumina_sources.sh's generated-grch38, with
#      --sex none (which must give that set's reads), female and male; each
#      is aligned to REFERENCE with minimap2 -ax sr and measured
#      (illumina_stats.py sources) into RESULTS/sets/generated-grch38-SEX;
#   3. fit_composition.py compare: RESULTS/composition_compare.tsv (per set
#      and mate, the share of mitochondrial reads, and the depth of chrX and
#      chrY relative to the autosomes over the none set's, with the runs'
#      from SOURCES), and RESULTS/run.tsv.
#
# Environment (defaults in brackets):
#   PAIRS    [200000]  SEED [1]  THREADS [8]
#   RESULTS  [scripts/acceptance/calibrate/illumina/results/composition]
#   SOURCES  [scripts/acceptance/calibrate/illumina/results/sources]
#   MMI      [WORK/reference.mmi, built with minimap2 -x sr -d]
#   WORK     [a new temporary directory, removed at exit unless KEEP_WORK=1;
#            an index already in WORK is reused]
# Run from the repository root. Needs go, minimap2 and python3 (standard
# library only). The index is 9 GB (minimap2 takes about 11 GB of memory);
# a run takes about 15 minutes once it is built.

set -euo pipefail

die() { echo "illumina_composition.sh: $*" >&2; exit 1; }

[[ $# -eq 2 ]] || die "usage: $0 REFERENCE.fa CHRM.fa"
ref="$1"
chrm="$2"
[[ -s "$ref" ]] || die "reference $ref not found"
[[ -s "$ref.fai" ]] || die "reference index $ref.fai not found (samtools faidx $ref)"
[[ -s "$chrm" ]] || die "mitochondrial genome $chrm not found"
for tool in go minimap2 python3; do
	command -v "$tool" >/dev/null 2>&1 || die "$tool not found on PATH"
done
[[ -f go.mod ]] || die "run from the repository root"
pairs="${PAIRS:-200000}"
seed="${SEED:-1}"
threads="${THREADS:-8}"
results="${RESULTS:-scripts/acceptance/calibrate/illumina/results/composition}"
sources="${SOURCES:-scripts/acceptance/calibrate/illumina/results/sources}"
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cal="$here/calibrate/illumina"
stats="$cal/illumina_stats.py"
fit="$cal/fit_composition.py"
[[ -s "$sources/sources_compare.tsv" ]] || die "no $sources/sources_compare.tsv (run illumina_sources.sh)"

work="${WORK:-}"
made_work=""
if [[ -z "$work" ]]; then
	work="$(mktemp -d)"
	made_work=1
fi
mkdir -p "$work/gen" "$results/sets"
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
awk '/^>/ { n++ } n == 1' "$chrm" >"$work/chrM.fa"

# 1. The default copy number.
python3 -I "$fit" fit "$results" "$sources" "$ref"

# 2. Generated as each sex.
echo "Building phantom-science ..."
CGO_ENABLED=0 go build -o "$work/phantom-science" .
for sex in none female male; do
	name="generated-grch38-$sex"
	out="$work/gen/$name"
	rm -rf "$out"
	mkdir -p "$out" "$results/sets/$name"
	printf '{"sample_name":"gen","lane":1,"read_length":151,"reads_per_batch":%s,"total_batches":1,"paired_end":true}\n' "$pairs" >"$out/config.json"
	echo "Generating $pairs pairs, --sex $sex ..."
	"$work/phantom-science" generate --config "$out/config.json" --reference "$ref" --illumina-profile novaseq6000-pooled \
		--sex "$sex" --seed "$seed" --output "$out/fastq" >"$out/generate.log" 2>&1 || die "generate --sex $sex failed; see $out/generate.log"
	grep -h '\[info\] Sample:' "$out/generate.log" || true
	echo "Measuring $name ..."
	minimap2 -ax sr -t "$threads" "$mmi" "$out/fastq/gen_S1_L001_R1_001.fastq" "$out/fastq/gen_S1_L001_R2_001.fastq" 2>"$work/$name.minimap2.log" |
		python3 -I "$stats" sources "$results/sets/$name" "$work/chrM.fa"
done

# 3. Compare.
python3 -I "$fit" compare "$results" "$sources"
{
	printf 'key\tvalue\n'
	printf 'date\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
	printf 'git\t%s\n' "$(git rev-parse HEAD)$(git diff --quiet || echo '+dirty')"
	printf 'pairs\t%s\n' "$pairs"
	printf 'seed\t%s\n' "$seed"
	printf 'minimap2\t%s\n' "$(minimap2 --version)"
} >"$results/run.tsv"
echo "Results in $results"
