#!/usr/bin/env bash
# Fresh, conda-only antiSMASH 7.1.1 installation and real fungal smoke test.
set -Eeuo pipefail

ENV_NAME="antismash_7"
OLD_ENVS=("antismash_proj" "antismash_repair" "antismash_6_1_clean")
LOG_DIR="/tmp/hyphae_antismash7_logs"
TEST_FASTA="/tmp/test_bgc.fna"
TEST_OUTPUT="/tmp/test_antismash7_output"
mkdir -p "$LOG_DIR"

stamp() { date '+%Y-%m-%dT%H:%M:%S%z'; }
say() { printf '[%s] %s\n' "$(stamp)" "$*"; }
fail() { printf '\n❌ FAILED at %s\n   Error: %s\n   Do not proceed. Fix the stated issue before retrying.\n' "$1" "$2" >&2; exit 1; }
run() {
  local step="$1"; shift
  local log="$LOG_DIR/${step}.log"
  say "COMMAND: $(printf '%q ' "$@")"
  if "$@" >"$log" 2>&1; then cat "$log"; else cat "$log" >&2; fail "$step" "$(tail -n 30 "$log")"; fi
}

command -v conda >/dev/null 2>&1 || fail "PRECHECK" "conda was not found on PATH"
say "STEP 1: remove old antiSMASH environments and clean conda caches"
for environment in "${OLD_ENVS[@]}" "$ENV_NAME"; do
  say "COMMAND: conda env remove -n $environment -y"
  conda env remove -n "$environment" -y >"$LOG_DIR/remove_${environment}.log" 2>&1 || true
  cat "$LOG_DIR/remove_${environment}.log" || true
  orphan="$(conda info --base)/envs/$environment"
  if [[ -d "$orphan" ]]; then
    say "COMMAND: rm -rf $orphan"
    rm -rf "$orphan"
  fi
done
run "CONDA_CACHE_CLEAN" conda clean --all -y

say "STEP 2: create a new minimal antiSMASH 7.1.1 conda environment"
run "CONDA_CREATE" conda create -n "$ENV_NAME" -c bioconda -y "antismash=7.1.1"

say "STEP 3: verify active binary and solver-selected Python"
run "ANTISMASH_VERSION" conda run -n "$ENV_NAME" antismash --version
version="$(conda run -n "$ENV_NAME" antismash --version 2>&1)"
[[ "$version" == *"7.1.1"* ]] || fail "ANTISMASH_VERSION" "expected antiSMASH 7.1.1, received: $version"
run "PYTHON_VERSION" conda run -n "$ENV_NAME" python --version
run "ANTISMASH_PATH" conda run -n "$ENV_NAME" which antismash

say "STEP 4: download databases after successful binary verification"
run "DATABASE_HELP" conda run -n "$ENV_NAME" download-antismash-databases --help
run "DATABASE_DOWNLOAD" conda run -n "$ENV_NAME" download-antismash-databases
run "ANTISMASH_PREREQS" conda run -n "$ENV_NAME" antismash --prepare-data

say "STEP 5: fetch real 100 kb Af293 chromosome 1 and run fungal antiSMASH"
run "FETCH_NCBI" curl --fail --location --retry 3 --silent --show-error \
  'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_007194.1&seq_start=1&seq_stop=100000&rettype=fasta&retmode=text' \
  --output "$TEST_FASTA"
[[ "$(head -n 1 "$TEST_FASTA")" == ">"* ]] || fail "FETCH_NCBI" "response was not FASTA"
[[ "$(awk '!/^>/ {n += length($0)} END {print n+0}' "$TEST_FASTA")" == "100000" ]] || fail "FETCH_NCBI" "expected 100000 bases"
rm -rf "$TEST_OUTPUT"
run "ANTISMASH_REAL_TEST" conda run -n "$ENV_NAME" antismash --taxon fungi --genefinding-tool glimmerhmm "$TEST_FASTA" --output-dir "$TEST_OUTPUT" --cpus 2
[[ -n "$(find "$TEST_OUTPUT" -type f -maxdepth 2 -print -quit)" ]] || fail "ANTISMASH_REAL_TEST" "output directory is empty"

printf '\n✅ antiSMASH 7.1.1 installed via conda. Ready.\n   Activate with: conda activate %s\n   Binary: %s\n   Then run: antismash --version\n   Then run HYPHAE pipeline\n' "$ENV_NAME" "$(conda run -n "$ENV_NAME" which antismash)"
