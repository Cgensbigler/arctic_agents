#!/bin/bash
set -Eeuo pipefail

if [[ $# -lt 2 ]]; then
    echo "Usage: $0 <input_genome.fna> <output_directory> [--taxon fungi] [--genefinding-tool glimmerhmm] ..."
    exit 1
fi

INPUT_GENOME="$1"
OUTPUT_DIR="$2"
shift 2

if [[ ! -f "$INPUT_GENOME" ]]; then
    echo "❌ Input genome not found: $INPUT_GENOME"
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

INPUT_GENOME_ABS="$(cd "$(dirname "$INPUT_GENOME")" && pwd)/$(basename "$INPUT_GENOME")"
OUTPUT_DIR_ABS="$(cd "$OUTPUT_DIR" && pwd)"

echo "Running antiSMASH in Docker..."
echo "  Input: $INPUT_GENOME_ABS"
echo "  Output: $OUTPUT_DIR_ABS"
echo "  Options: $*"

# Override entrypoint to avoid command concatenation
# Run antiSMASH directly with explicit path
docker run --rm \
  --entrypoint '' \
  -v "$INPUT_GENOME_ABS:/input/genome.fna:ro" \
  -v "$OUTPUT_DIR_ABS:/output:rw" \
  antismash/standalone:6.1.1 \
  /usr/local/bin/antismash /input/genome.fna --output-dir /output "$@"

echo "✅ antiSMASH complete"
echo "   Output: $OUTPUT_DIR_ABS"

