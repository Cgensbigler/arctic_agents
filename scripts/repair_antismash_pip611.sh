#!/usr/bin/env bash
# Pip-only antiSMASH 6.1.1 repair. No pip/conda package mixing occurs here.
set -Eeuo pipefail

VENV_DIR="${HYPHAE_ANTISMASH_VENV:-$HOME/antismash_venv}"
TEST_FASTA="/tmp/test_bgc.fna"
TEST_OUTPUT="/tmp/test_antismash_output"
LOG_DIR="/tmp/hyphae_antismash_pip_repair_logs"
mkdir -p "$LOG_DIR"

stamp() { date '+%Y-%m-%dT%H:%M:%S%z'; }
note() { printf '[%s] %s\n' "$(stamp)" "$*"; }
fail() { printf '\n❌ FAILED at %s\n   Error: %s\n   Do not proceed. Fix the stated issue before retrying.\n' "$1" "$2" >&2; exit 1; }
run() {
  local step="$1"; shift
  local log="$LOG_DIR/${step}.log"
  note "COMMAND: $(printf '%q ' "$@")"
  if "$@" >"$log" 2>&1; then cat "$log"; else cat "$log" >&2; fail "$step" "$(tail -n 30 "$log")"; fi
}

note "STEP 1: clean requested old conda environments and antiSMASH cache"
command -v conda >/dev/null 2>&1 || fail "CLEANUP" "conda was not found on PATH"
for environment in antismash_proj antismash_repair antismash_6_1_clean; do
  note "COMMAND: conda env remove -n $environment -y"
  conda env remove -n "$environment" -y >"$LOG_DIR/remove_${environment}.log" 2>&1 || true
  cat "$LOG_DIR/remove_${environment}.log" || true
  orphan="$(conda info --base)/envs/$environment"
  if [[ -d "$orphan" ]]; then
    note "COMMAND: rm -rf $orphan"
    rm -rf "$orphan"
  fi
done
run "CONDA_CACHE_CLEAN" conda clean --all -y
cache_dir="${XDG_CACHE_HOME:-$HOME/.cache}/antismash"
if [[ -e "$cache_dir" ]]; then
  [[ "$cache_dir" == */.cache/antismash || "$cache_dir" == */antismash ]] || fail "CACHE_CLEAN" "refusing unexpected target: $cache_dir"
  note "COMMAND: rm -rf $cache_dir"
  rm -rf "$cache_dir"
fi

note "STEP 2: require a real Python 3.9 interpreter for a non-conda venv"
command -v python3.9 >/dev/null 2>&1 || fail "PYTHON_3_9" "python3.9 is not installed. Install a standalone Python 3.9 runtime, then rerun; this script will not substitute conda Python."
[[ "$(python3.9 -c 'import sys; print(f"{sys.version_info.major}.{sys.version_info.minor}")')" == "3.9" ]] || fail "PYTHON_3_9" "python3.9 did not report version 3.9"

note "STEP 3: create fresh Python 3.9 virtual environment and install antiSMASH"
rm -rf "$VENV_DIR"
run "VENV_CREATE" python3.9 -m venv "$VENV_DIR"
# shellcheck disable=SC1091
source "$VENV_DIR/bin/activate"
run "PIP_UPGRADE" python -m pip install --upgrade pip
run "PIP_INSTALL_ANTISMASH" python -m pip install "antismash==6.1.1"

note "STEP 4: verify antiSMASH binary before any database activity"
run "ANTISMASH_VERSION" "$VENV_DIR/bin/antismash" --version
version="$($VENV_DIR/bin/antismash --version 2>&1)"
[[ "$version" == *"6.1.1"* ]] || fail "ANTISMASH_VERSION" "expected antiSMASH 6.1.1, received: $version"

note "STEP 5: download databases only after binary verification"
run "DATABASE_HELP" "$VENV_DIR/bin/download-antismash-databases" --help
run "DATABASE_DOWNLOAD" "$VENV_DIR/bin/download-antismash-databases"

note "STEP 6: fetch a real 100 kb Af293 sequence and run fungal antiSMASH"
run "FETCH_NCBI" curl --fail --location --retry 3 --silent --show-error \
  'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_007194.1&seq_start=1&seq_stop=100000&rettype=fasta&retmode=text' \
  --output "$TEST_FASTA"
[[ "$(head -n 1 "$TEST_FASTA")" == ">"* ]] || fail "FETCH_NCBI" "response was not FASTA"
[[ "$(awk '!/^>/ {n += length($0)} END {print n+0}' "$TEST_FASTA")" == "100000" ]] || fail "FETCH_NCBI" "response was not exactly 100000 bases"
rm -rf "$TEST_OUTPUT"
run "ANTISMASH_REAL_TEST" "$VENV_DIR/bin/antismash" "$TEST_FASTA" --output-dir "$TEST_OUTPUT" --cpus 2 --taxon fungi --genefinding-tool glimmerhmm --hmmdetection full
[[ -n "$(find "$TEST_OUTPUT" -type f -maxdepth 2 -print -quit)" ]] || fail "ANTISMASH_REAL_TEST" "output directory is empty"

printf '\n✅ antiSMASH 6.1.1 installed via pip. Ready.\n   Binary: %s\n   Use: source %s/bin/activate && antismash --version\n' "$VENV_DIR/bin/antismash" "$VENV_DIR"
