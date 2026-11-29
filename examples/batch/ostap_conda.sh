#!/usr/bin/env bash
set -euo pipefail

# =============================================================================
## Example of the script for execution of ostap in batch mode
#  1. source the driving script 
#  2. clone ostap from GitHub
#  3. download, install & activate (mini)conda environment into temporary directory
#  4. add missing packages/ingredients to (mini)conda
#  5. build & install cloned version of ostap against (mini)conda environment
#  6. the actual processing 
#  7  final-cleanup
# =============================================================================

# =============================================================================
## Prevent sourcing the script so environment variables do not leak into the caller shell
# =============================================================================
if [[ "${BASH_SOURCE[0]}" != "$0" ]]; then
    echo "ERROR: This script must be executed, not sourced (run './$(basename "${BASH_SOURCE[0]}")' or 'bash ...')." >&2
    return 1 2>/dev/null || exit 1
fi
# =============================================================================

# =============================================================================
## 1. source the driving script 
# =============================================================================
batch_env=""

if [[ -n "${1:-}" && -f "${1:-}" ]]; then
    batch_env="${1}"
elif [[ -n "${1:-}" && -d "${1:-}" && -f "${1:-}/batch.sh" ]]; then
    batch_env="${1}/batch.sh"
elif [[ -n "${OSTAP_BATCH_ENV:-}" && -d "${OSTAP_BATCH_ENV:-}" && -f "${OSTAP_BATCH_ENV:-}/batch.sh" ]]; then
    batch_env="${OSTAP_BATCH_ENV}/batch.sh"
elif [[ -n "${OSTAP_BATCH_ENV:-}" && -f "${OSTAP_BATCH_ENV:-}" ]]; then
    batch_env="${OSTAP_BATCH_ENV}"
elif [[ -n "${BASH_SOURCE[0]:-}" && -f "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" 2>/dev/null && pwd)/batch.sh" ]]; then
    batch_env="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" 2>/dev/null && pwd)/batch.sh"
elif [[ -f "${PWD}/batch.sh" ]]; then
    batch_env="${PWD}/batch.sh"
fi

if [[ -z "${batch_env}" ]]; then
    printf 'error: unable to locate batch.sh\n' >&2
    return 1 2>/dev/null || exit 1
fi

source "${batch_env}"

# =============================================================================
## 2. clone ostap from Github 
# =============================================================================
repo_dir=$(step "Git-CLONE" repo_clone "https://github.com/OstapHEP/ostap.git" "master" "ostap")
OSTAP_SOURCE=${repo_dir}

# =============================================================================
#  3. download, install & activate (mini)conda environment into temporary directory
# =============================================================================
step "CONDA" conda_install_yml "${OSTAP_SOURCE}/ostap-build-env.yml"

# =============================================================================
#  4. add missing packages/ingredients to (mini)conda
# =============================================================================
step "Add BerkeleyDB"  berkeleydb_install "${CONDA_PREFIX}"

step "Add PIP-stuff"   pip_install         terminaltables3 pragmastat cpufeature

# =============================================================================
#  5. build & install cloned version of ostap against (mini)conda environment
# =============================================================================

OSTAP_BUILD="$(batch_make_dir BUILD)" 
OSTAP_INSTALL="$(batch_make_dir INSTALL)" 
source "${OSTAP_SOURCE}/.aux/.build-ostap" "${OSTAP_SOURCE}" "${OSTAP_INSTALL}" "${OSTAP_BUILD}"


# =============================================================================
##                                                                      The END
# =============================================================================
