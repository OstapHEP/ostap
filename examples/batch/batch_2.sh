#!/usr/bin/env bash
set -euo pipefail

cat <<'EOF'
╔═══════════════════════════════════════════════════════════════════╗
║ OSTAP BATCH RUNNER                                                ║
╠═══════════════════════════════════════════════════════════════════╣
║ What it does:                                                     ║
║  1. Download & source the driving batch script.                   ║
║  2. Download, install & activate (mini)conda ostaphep environment ║ 
║  3. Add missing packages/ingredients to (mini)conda               ║
║  4. Make the actual processing                                    ║
║  5. Run the final cleanup                                         ║
╚═══════════════════════════════════════════════════════════════════╝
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
#  2. download, install & activate (mini)conda ostaphep environment into temporary directory
# =============================================================================
step "CONDA" conda_install_tmp "ostap-env" ostaphep root libdb gdbm 

# =============================================================================
#  3. add missing packages/ingredients to (mini)conda
# =============================================================================
step "Add BerkeleyDB"  berkeleydb_install "${CONDA_PREFIX}"

step "Add PIP-stuff"   pip_install         terminaltables3 pragmastat cpufeature


# =============================================================================
#  4. the actual processing 
# =============================================================================
ostap -b
check-dependencies 

# =============================================================================
#  5.  final-cleanup (automatic) 
# =============================================================================

# =============================================================================
##                                                                      The END
# =============================================================================
