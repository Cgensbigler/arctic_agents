#!/usr/bin/env bash
# Retain only the two final reference runs. Review the list before execution.
set -euo pipefail
repo_root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$repo_root"
find runs -maxdepth 1 -mindepth 1 -type d \
  ! -name 'final_11_agent_SRR17970480_FINAL' \
  ! -name 'final_11_agent_SRR17970481_FINAL' \
  -exec rm -rf {} +
