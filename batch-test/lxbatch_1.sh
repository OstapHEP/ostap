#!/usr/bin/env bash
set -euo pipefail

cat <<'EOF'
╔═════════════════════════════════════════════════════════════════════════════╗
║ OSTAP BATCH RUNNER                                                          ║
╠═════════════════════════════════════════════════════════════════════════════╣
║ What it does:                                                               ║
║   1. Download & source the driving batch script.                            ║
║   2. Clone Ostap from GitHub.                                               ║
║   3. Download, install and activate temporary (Mini)Conda in a temp dir.    ║
║   4. Add missing packages/ingredients to (Mini)Conda.                       ║
║   5. Build and installs the cloned Ostap against the Conda environment.     ║
║   6. Make the actual processing                                             ║
║   7. Run the final cleanup.                                                 ║
╚═════════════════════════════════════════════════════════════════════════════╝
EOF

# =============================================================================
## Prevent sourcing the script so environment variables do not leak into the caller shell
# =============================================================================
if [[ "${BASH_SOURCE[0]}" != "$0" ]]; then
    echo "ERROR: This script must be executed, not sourced (run './$(basename "${BASH_SOURCE[0]}")' or 'bash ...')." >&2
    return 1 2>/dev/null || exit 1
fi
# =============================================================================

# =============================================================================
## 1. Download & source the driving script 
# =============================================================================
# Resolve directory of this script, CWD, executable in PATH, or fallback to GitHub
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
batch_script=".ostap-batch-env.sh"
batch_url="https://raw.githubusercontent.com/OstapHEP/ostap/refs/heads/master/batch-env/${batch_script}"

if   [[ -f "${script_dir}/${batch_script}" ]]; then
  source "${script_dir}/${batch_script}"
elif [[ -f "${PWD}/${batch_script}" ]]; then
  source "${PWD}/${batch_script}"
elif path_hit="$(command -v "$batch_script" 2>/dev/null)" && [[ -x "$path_hit" ]]; then
  source "$path_hit"
else
  tmp_file="$(mktemp)"
  curl -fsSL "$batch_url" -o "$tmp_file"
  source "$tmp_file"
  rm -f  "$tmp_file"
fi

# =============================================================================
## 2. Clone ostap from Github 
# =============================================================================
repo_dir=$(step "Git-CLONE" repo_clone "https://github.com/OstapHEP/ostap.git" "master" "ostap")
OSTAP_SOURCE=${repo_dir}

# =============================================================================
#  3. Download, install & activate (mini)conda environment into temporary directory
# =============================================================================
step "CONDA" conda_install_yml "${OSTAP_SOURCE}/ostap-build-env.yml"

# =============================================================================
#  4. Add missing packages/ingredients to (mini)conda
# =============================================================================
step "Add BerkeleyDB"  berkeleydb_install "${CONDA_PREFIX}"

step "Add PIP-stuff"   pip_install         terminaltables3 pragmastat cpufeature

# =============================================================================
#  5. Build & install cloned version of ostap against (mini)conda environment
# =============================================================================

OSTAP_BUILD="$(batch_make_dir BUILD)" 
OSTAP_INSTALL="$(batch_make_dir INSTALL)" 
source "${OSTAP_SOURCE}/.aux/.build-ostap" "${OSTAP_SOURCE}" "${OSTAP_INSTALL}" "${OSTAP_BUILD}"

# =============================================================================
#  6. The actual processing 
# =============================================================================
ostap -b
check-dependencies 
OSTAP_BATCH=1 ctest --test-dir ${OSTAP_BUILD} -j4 --output-on-failure 

# =============================================================================
#  7. Final-cleanup (automatic) 
# =============================================================================

# =============================================================================
##                                                                      The END
# =============================================================================
