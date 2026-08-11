#!/usr/bin/env bash
# Verify the official antiSMASH Docker image and run a real fungal smoke test.
set -Eeuo pipefail

IMAGE="antismash/standalone:6.1.1"
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WRAPPER="$ROOT_DIR/scripts/hyphae_run_antismash_docker.sh"
TEST_DIR="/tmp/hyphae_antismash_docker_test"
FASTA="$TEST_DIR/NC_007194.1_1_100000.fna"
OUTPUT="$TEST_DIR/output"

stamp() { date '+%Y-%m-%dT%H:%M:%S%z'; }
say() { printf '[%s] %s\n' "$(stamp)" "$*"; }
fail() { printf '\n❌ FAILED at %s\n   Error: %s\n' "$1" "$2" >&2; exit 1; }
run() { say "COMMAND: $(printf '%q ' "$@")"; "$@"; }

say "STEP 1: check Docker Desktop"
command -v docker >/dev/null 2>&1 || fail "DOCKER_CHECK" "Docker not found. Install Docker Desktop: https://docs.docker.com/desktop/install/mac-install/"
run docker --version
docker info >/dev/null 2>&1 || fail "DOCKER_CHECK" "Docker is installed but its daemon is unavailable; start Docker Desktop."

say "STEP 2: pull official antiSMASH standalone image"
run docker pull "$IMAGE"
run docker run --rm "$IMAGE" antismash --version

say "STEP 3: fetch a real 100 kb Af293 chromosome-1 sequence"
mkdir -p "$TEST_DIR"
run curl --fail --location --retry 3 --silent --show-error \
  'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_007194.1&seq_start=1&seq_stop=100000&rettype=fasta&retmode=text' \
  --output "$FASTA"
[[ "$(head -n 1 "$FASTA")" == ">"* ]] || fail "FETCH_NCBI" "NCBI response was not FASTA"
[[ "$(awk '!/^>/ {n += length($0)} END {print n+0}' "$FASTA")" == "100000" ]] || fail "FETCH_NCBI" "expected exactly 100000 bases"

say "STEP 4: test fungal antiSMASH through the host-output wrapper"
rm -rf "$OUTPUT"
run "$WRAPPER" "$FASTA" "$OUTPUT" --taxon fungi --genefinding-tool glimmerhmm --cpus 2
[[ -n "$(find "$OUTPUT" -type f -maxdepth 2 -print -quit)" ]] || fail "ANTISMASH_TEST" "output directory is empty"

printf '\n✅ antiSMASH 6.1.1 ready via Docker.\n   Image: %s\n   Wrapper: %s INPUT_FASTA OUTPUT_DIR --taxon fungi --genefinding-tool glimmerhmm\n   Output is mounted on the host and can be parsed by Hyphae.\n' "$IMAGE" "$WRAPPER"
