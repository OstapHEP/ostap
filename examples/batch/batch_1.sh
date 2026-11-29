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
project_repo="https://github.com/OstapHEP/ostap.git"
project_ref="master"
base_tmp=$(mktemp -d -t "ostap-$(LC_ALL=C date '+%Y-%b-%d')-OSTAP-BATCH-GIT-$$-XXXXXXXX")
clone_tmp="${base_tmp}/tmp"
clean_env_dir="${base_tmp}/batch-env"

mkdir -p "${clone_tmp}"
git clone --depth 1 --filter=blob:none --sparse --branch "${project_ref}" "${project_repo}" "${clone_tmp}"
git -C "${clone_tmp}" sparse-checkout set --cone batch-env

mkdir -p "${clean_env_dir}"
cp    -a "${clone_tmp}/batch-env/." "${clean_env_dir}/"
rm   -rf "${clone_tmp}"

source "${clean_env_dir}/batch.sh"

tmp_trap_add  'rm -rf -- "${base_tmp}"' EXIT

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
#  6. the actual processing 
# =============================================================================
ostap -b
check-dependencies 

# =============================================================================
#  7.  final-cleanup (automatic) 
# =============================================================================

# =============================================================================
##                                                                      The END
# =============================================================================
