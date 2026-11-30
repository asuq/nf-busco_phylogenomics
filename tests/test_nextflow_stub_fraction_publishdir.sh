#!/usr/bin/env bash

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." >/dev/null 2>&1 && pwd -P)"
TMP_ROOT="$(mktemp -d "${TMPDIR:-/tmp}/nf-busco-frac-label.XXXXXX")"
OUT_DIR="$TMP_ROOT/output"
WORK_DIR="$TMP_ROOT/work"
NO_CONTAINER_CONFIG="$TMP_ROOT/no_container.config"
TRACE_FILE="$TMP_ROOT/trace.txt"

cleanup() {
	rm -rf "$TMP_ROOT"
}
trap cleanup EXIT

fail() {
	printf 'FAIL: %s\n' "$*" >&2
	exit 1
}

assert_path_exists() {
	[ -e "$1" ] || fail "expected path to exist: $1"
}

cd "$REPO_ROOT"

cat >"$NO_CONTAINER_CONFIG" <<'CONFIG'
params.max_cpus = 8
params.max_memory = 128.GB
params.max_time = 12.h
process.container = null
singularity.enabled = false
docker.enabled = false
apptainer.enabled = false
process {
    withLabel: process_single {
        cpus = 1
        memory = '1 GB'
        time = '1h'
    }
    withLabel: process_low {
        cpus = 1
        memory = '1 GB'
        time = '1h'
    }
    withLabel: process_medium {
        cpus = 1
        memory = '1 GB'
        time = '1h'
    }
    withLabel: process_high {
        cpus = 1
        memory = '1 GB'
        time = '1h'
    }
    withLabel: process_high_memory {
        cpus = 1
        memory = '1 GB'
        time = '1h'
    }
}
CONFIG

run_stub() {
	local lineage=$1
	local label=$2
	local out_dir="$OUT_DIR/$label"
	local trace_file="$TRACE_FILE-$label"

	nextflow run main.nf \
		-c "$NO_CONTAINER_CONFIG" \
		-stub-run \
		-profile test,local \
		-ansi-log false \
		-work-dir "$WORK_DIR/$label" \
		-with-trace "$trace_file" \
		--sample "$TMP_ROOT/samples.csv" \
		--lineage "$lineage" \
		--outdir "$out_dir"

	assert_path_exists "$out_dir/busco/species_1/busco_output"
	assert_path_exists "$out_dir/busco/species_2/busco_output"
	assert_path_exists "$out_dir/seqs/trimmed/geneA_columns.txt"
	assert_path_exists "$out_dir/frac100pct_results/concat.faa"
	assert_path_exists "$out_dir/frac100pct_results/partitions.nex"
	assert_path_exists "$out_dir/frac100pct_results/frac100pct.iqtree"
	grep -Fq concat_alignments "$trace_file"
	grep -Fq run_iqtree "$trace_file"
}

printf 'sample,fasta\nspecies_1,%s\nspecies_2,%s\n' \
	"$REPO_ROOT/test/species_1_genome.fasta" "$REPO_ROOT/test/species_1_genome.fasta" >"$TMP_ROOT/samples.csv"
mkdir -p "$TMP_ROOT/frozen_lineage"
touch "$TMP_ROOT/frozen_lineage/dataset.cfg"

run_stub bacteria_odb10 downloaded
grep -Fq download_busco_dataset "$TRACE_FILE-downloaded"

run_stub "$TMP_ROOT/frozen_lineage" staged
if grep -Fq download_busco_dataset "$TRACE_FILE-staged"; then
	fail 'the staged lineage unexpectedly ran the downloader'
fi

printf 'Nextflow fraction publishDir stub test passed\n'
