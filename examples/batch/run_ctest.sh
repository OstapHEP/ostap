#!/usr/bin/env bash
set -euo pipefail

cat <<'EOF'
╔════════════════════════════════════════════════════════════════════╗
║ OSTAP BATCH RUNNER                                                 ║
╠════════════════════════════════════════════════════════════════════╣
║ What it does:					        	     ║
║  1. Download & source the driving batch script.                    ║
║  2. Clone ostap from github                                        ║
║  3. Build&install cloned version of ostap against LCG/cvmfs-build  ║
║  4. Run ctest-test in batch mode                                   ║
║  5. Run the final-cleanup                                          ║
╚════════════════════════════════════════════════════════════════════╝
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
#  3. Build & install cloned version of ostap against LCG/cvmfs 
# =============================================================================

OSTAP_BUILD="$(batch_make_dir BUILD)" 
OSTAP_INSTALL="$(batch_make_dir INSTALL)"
LCG="dev3/latest"
PLATFORM="x86_64-el9-clang22-opt"
source "${OSTAP_SOURCE}/.aux/.build-lcg" "${LCG}" "${PLATFORM}" "${OSTAP_SOURCE}" "${OSTAP_BUILD}" "${OSTAP_INSTALL}"

step "Add PIP-stuff"   pip_install         terminaltables3 pragmastat cpufeature

# =============================================================================
#  4. The actual processing 
# =============================================================================
ostap -b
check-dependencies 
( cd $OSTAP_BUILD ; ostap_batch=1 ctest -j4 -E "ipypa" --output-on-failure )

FILE="$OSTAP_BUILD/Testing/Temporary/CTestCostData.txt"
if [ -f "$FILE" ] && [ -r "$FILE" ]; then
    if command -v ostap-table >/dev/null 2>&1; then
        awk 'NF >= 3 && $1 != "---"' "$FILE" | \
        sort -k 3,3n | \
        awk 'BEGIN {print "# | Name | time[s]"} {printf "%d | %s | %.1f\n", NR, $1, $3}' | \
        ostap-table -t "CTest Execution Times"
    else
        awk 'NF >= 3 && $1 != "---"' "$FILE" | \
        sort -k 3,3n | \
        awk 'BEGIN {print "# | Name | time[s]"} {printf "%d | %s | %.1f\n", NR, $1, $3}' | \
        column -t -s '|'
    fi    
fi

# =============================================================================
#  5. Final-cleanup (automatic) 
# =============================================================================

# =============================================================================
##                                                                      The END
# =============================================================================
