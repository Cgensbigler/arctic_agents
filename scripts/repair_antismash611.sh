#!/usr/bin/env bash
# Rebuild antiSMASH 6.1.1 as a conda-only environment and run a real NCBI
# 100 kb Af293 chromosome-1 slice as a minimal functional smoke test.
set -Eeuo pipefail

ENV_NAME="antismash_proj"
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENV_FILE="$ROOT_DIR/environment_antismash611.yml"
WORK_DIR="${HYPHAE_ANTISMASH_TEST_DIR:-$ROOT_DIR/.antismash611_test}"
DB_DIR="${HYPHAE_ANTISMASH_DB_DIR:-$ROOT_DIR/.antismash611_databases}"
TEST_FASTA="$WORK_DIR/NC_007194.1_1_100000.fna"
TEST_OUTPUT="$WORK_DIR/output"

fail() { echo "FAILED: $*" >&2; exit 1; }
trap 'fail "command failed at line $LINENO"' ERR

command -v conda >/dev/null 2>&1 || fail "conda was not found on PATH"
[[ -f "$ENV_FILE" ]] || fail "missing environment file: $ENV_FILE"

echo "[1/7] Inspecting current environment (if present)"
if conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
  conda run -n "$ENV_NAME" python - <<'PY' || true
import importlib.metadata
for package in ("antismash", "biopython", "numpy", "scipy"):
    try:
        print(f"{package}={importlib.metadata.version(package)}")
    except importlib.metadata.PackageNotFoundError:
        print(f"{package}=not-installed")
PY
fi

echo "[2/7] Deactivating local shell context and removing $ENV_NAME"
conda deactivate >/dev/null 2>&1 || true
conda env remove -n "$ENV_NAME" -y >/dev/null 2>&1 || true

echo "[3/7] Purging conda caches"
conda clean --all -y

echo "[4/7] Creating fresh conda-only antiSMASH 6.1.1 environment"
# The legacy MUSCLE-3 label is intentionally lower-priority than the current
# channels. Flexible resolution allows that one explicit legacy requirement.
CONDA_CHANNEL_PRIORITY=flexible conda env create --file "$ENV_FILE"

echo "[5/7] Verifying executable and locked direct dependency versions"
VERSION="$(conda run -n "$ENV_NAME" antismash --version)"
printf '%s\n' "$VERSION"
[[ "$VERSION" == *"6.1.1"* ]] || fail "expected antiSMASH 6.1.1, got: $VERSION"
conda run -n "$ENV_NAME" python - <<'PY'
import importlib.metadata as metadata
expected = {"antismash": "6.1.1", "biopython": "1.78"}
for name, prefix in expected.items():
    version = metadata.version(name)
    if not version.startswith(prefix):
        raise SystemExit(f"{name}={version}; expected {prefix}")
print("direct package verification passed")
PY

echo "[6/7] Downloading antiSMASH databases and checking prerequisites"
mkdir -p "$WORK_DIR" "$DB_DIR"
conda run -n "$ENV_NAME" download-antismash-databases "$DB_DIR"
conda run -n "$ENV_NAME" antismash --check-prereqs --databases "$DB_DIR"

echo "[7/7] Fetching a real 100 kb NCBI Af293 sequence and running antiSMASH"
curl --fail --location --retry 3 --silent --show-error \
  'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_007194.1&seq_start=1&seq_stop=100000&rettype=fasta&retmode=text' \
  --output "$TEST_FASTA"
[[ -s "$TEST_FASTA" ]] || fail "NCBI did not return the test FASTA"
BASES="$(awk '!/^>/ {n += length($0)} END {print n+0}' "$TEST_FASTA")"
[[ "$BASES" -eq 100000 ]] || fail "expected 100000 NCBI bases, received $BASES"
rm -rf "$TEST_OUTPUT"
conda run -n "$ENV_NAME" antismash "$TEST_FASTA" \
  --output-dir "$TEST_OUTPUT" --cpus 1 --taxon fungi --minimal --databases "$DB_DIR"
[[ -d "$TEST_OUTPUT" ]] || fail "antiSMASH did not create its output directory"

echo "READY: antiSMASH 6.1.1 is functional and database-configured"
echo "✅ antiSMASH ready for production"
