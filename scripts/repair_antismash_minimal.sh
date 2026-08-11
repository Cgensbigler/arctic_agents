#!/usr/bin/env bash
# Conda-only, fail-fast antiSMASH 6.1.1 repair.  Every command and its output
# are printed; failure stops the script immediately with the captured error.
set -Eeuo pipefail

ENV_NAME="antismash_6_1_clean"
OLD_ENVS=("antismash_proj" "antismash_repair")
TEST_FASTA="/tmp/test_bgc.fna"
TEST_OUTPUT="/tmp/test_antismash_output"
LOG_DIR="/tmp/hyphae_antismash_repair_logs"
DATABASE_HELP_URL="https://docs.antismash.secondarymetabolites.org/install/"
mkdir -p "$LOG_DIR"

timestamp() { date '+%Y-%m-%dT%H:%M:%S%z'; }
say() { printf '[%s] %s\n' "$(timestamp)" "$*"; }
failed() { printf '\n❌ FAILED at %s\n   Error: %s\n   Do not proceed. Fix this specific issue before retrying.\n' "$1" "$2" >&2; exit 1; }

run() {
  local step="$1"; shift
  local log="$LOG_DIR/${step// /_}.log"
  say "COMMAND: $(printf '%q ' "$@")"
  if "$@" >"$log" 2>&1; then
    cat "$log"
  else
    cat "$log" >&2
    failed "$step" "$(tail -n 30 "$log")"
  fi
}

command -v conda >/dev/null 2>&1 || failed "PRECHECK" "conda was not found on PATH"

say "STEP 1: remove old antiSMASH environments and caches"
for old in "${OLD_ENVS[@]}" "$ENV_NAME"; do
  say "COMMAND: conda env remove -n $old -y"
  conda env remove -n "$old" -y >"$LOG_DIR/remove_${old}.log" 2>&1 || true
  cat "$LOG_DIR/remove_${old}.log" || true
  # A failed conda transaction can leave a named directory that is no longer
  # a conda environment. The target is restricted to the requested env name.
  ORPHAN_PREFIX="$(conda info --base)/envs/$old"
  if [[ -d "$ORPHAN_PREFIX" ]]; then
    say "COMMAND: rm -rf $ORPHAN_PREFIX"
    rm -rf "$ORPHAN_PREFIX"
  fi
done
run "CONDA_CACHE_CLEAN" conda clean --all -y
# This target is deliberately exact and validated before deletion.
CACHE_DIR="${XDG_CACHE_HOME:-$HOME/.cache}/antismash"
if [[ -e "$CACHE_DIR" ]]; then
  [[ "$CACHE_DIR" == */.cache/antismash || "$CACHE_DIR" == */antismash ]] || failed "CACHE_CLEAN" "refusing unexpected cache target: $CACHE_DIR"
  say "COMMAND: rm -rf $CACHE_DIR"
  rm -rf "$CACHE_DIR"
fi

say "STEP 2: create fresh minimal conda environment"
# antiSMASH 6.1.1 has a hard Biopython-1.78 dependency. Current channels no
# longer publish that build for every platform, so the historical Bioconda
# compatibility label must be available to the solver. This does not pin or
# force a package version beyond antiSMASH itself.
run "CONDA_CREATE" env CONDA_CHANNEL_PRIORITY=flexible conda create -n "$ENV_NAME" -y \
  -c conda-forge -c bioconda -c bioconda/label/cf201901 "antismash=6.1.1"

say "STEP 3: verify antiSMASH import and binary before database setup"
run "ANTISMASH_VERSION" conda run -n "$ENV_NAME" antismash --version
VERSION="$(conda run -n "$ENV_NAME" antismash --version 2>&1)"
[[ "$VERSION" == *"6.1.1"* ]] || failed "ANTISMASH_VERSION" "expected antiSMASH 6.1.1, received: $VERSION"

say "STEP 4: show database-downloader help and download databases"
run "DATABASE_DOWNLOADER_HELP" conda run -n "$ENV_NAME" download-antismash-databases --help
say "COMMAND: download-antismash-databases (30-minute global timeout)"
DATABASE_LOG="$LOG_DIR/DATABASE_DOWNLOAD.log"
if python3 - "$DATABASE_LOG" <<'PY'
import subprocess, sys
with open(sys.argv[1], "w") as log:
    try:
        result = subprocess.run(["conda", "run", "-n", "antismash_6_1_clean", "download-antismash-databases"], stdout=log, stderr=subprocess.STDOUT, text=True, timeout=1800)
    except subprocess.TimeoutExpired:
        raise SystemExit("database download exceeded the 30-minute global timeout")
    raise SystemExit(result.returncode)
PY
then
  cat "$DATABASE_LOG"
else
  cat "$DATABASE_LOG" >&2 || true
  failed "DATABASE_DOWNLOAD" "database setup failed. See $DATABASE_LOG. Manual instructions: $DATABASE_HELP_URL"
fi
run "ANTISMASH_PREREQS" conda run -n "$ENV_NAME" antismash --check-prereqs

say "STEP 5: fetch and validate a real 100 kb NCBI Af293 chromosome-1 slice"
run "FETCH_TEST_GENOME" curl --fail --location --retry 3 --silent --show-error \
  'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_007194.1&seq_start=1&seq_stop=100000&rettype=fasta&retmode=text' \
  --output "$TEST_FASTA"
[[ "$(head -n 1 "$TEST_FASTA")" == ">"* ]] || failed "FETCH_TEST_GENOME" "NCBI response is not FASTA (missing header)"
BASES="$(awk '!/^>/ {count += length($0)} END {print count+0}' "$TEST_FASTA")"
[[ "$BASES" == "100000" ]] || failed "FETCH_TEST_GENOME" "expected 100000 bases, obtained $BASES"

say "STEP 6: run antiSMASH against the real fungal sequence"
rm -rf "$TEST_OUTPUT"
# Fungal input requires fungal gene finding; Prodigal is prokaryotic and would
# not be a valid production test for Af293.
run "ANTISMASH_REAL_TEST" conda run -n "$ENV_NAME" antismash "$TEST_FASTA" \
  --output-dir "$TEST_OUTPUT" --cpus 2 --taxon fungi --genefinding-tool glimmerhmm --hmmdetection full
[[ -d "$TEST_OUTPUT" && -n "$(find "$TEST_OUTPUT" -type f -maxdepth 2 -print -quit)" ]] || failed "ANTISMASH_REAL_TEST" "antiSMASH output directory is empty"

printf '\n✅ antiSMASH 6.1.1 ready for production\n   Environment: %s\n   Binary: %s\n   Test genome: %s\n   Test output: %s\n   Next: conda activate %s && cd %s\n' \
  "$ENV_NAME" "$(conda run -n "$ENV_NAME" which antismash)" "$TEST_FASTA" "$TEST_OUTPUT" "$ENV_NAME" "$(pwd)"
