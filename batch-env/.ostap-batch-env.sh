# ==============================================================================
# @file .ostap-batch-env.sh
# Portable POSIX-compatible entry point for the batch-env library
# (supports sh, dash, bash, zsh, and ksh).
#
# Intended usage:
#   Source this file at the top of a batch job script:
#     . /path/to/.ostap-batch-env.sh
# ==============================================================================

# Ensure this file is sourced rather than executed directly
if [ -n "${BASH_VERSION:-}" ]; then
  if [ "${BASH_SOURCE[0]}" = "${0}" ]; then
    printf '%s\n' "Error: this script must be sourced, not executed directly." >&2
    exit 1
  fi
elif [ -n "${ZSH_VERSION:-}" ]; then
  case "${ZSH_EVAL_CONTEXT:-}" in
    *:file*) ;;
    *)
      printf '%s\n' "Error: this script must be sourced, not executed directly." >&2
      exit 1
      ;;
  esac
elif [ -n "${KSH_VERSION:-}" ]; then
  # In ksh93, .sh.file differs from $0 when sourced
  if [ "${.sh.file:-$0}" = "$0" ]; then
    printf '%s\n' "Error: this script must be sourced, not executed directly." >&2
    exit 1
  fi
fi

# Enable strict error checking portably (`pipefail` enabled if supported)
set -eu
(set -o pipefail) 2>/dev/null && set -o pipefail

# Provide `local` fallback for classic ksh implementations lacking `local`
if ! command -v local >/dev/null 2>&1; then
  alias local=typeset
fi

# ==============================================================================
# Resolve directory of this script when shell exposes file path metadata;
# falls back to current directory if unavailable in strict POSIX sh/dash.
# ==============================================================================
_batch_detect_env_dir() {
  _src=""
  if [ -n "${BASH_VERSION:-}" ]; then
    _src="${BASH_SOURCE[0]}"
  elif [ -n "${ZSH_VERSION:-}" ]; then
    eval '_src="${(%):-%x}"'
  elif [ -n "${KSH_VERSION:-}" ]; then
    eval '_src="${.sh.file:-}"'
  fi

  if [ -n "$_src" ] && [ -e "$_src" ]; then
    (cd "$(dirname "$_src")" && pwd)
  else
    pwd
  fi
  unset _src
}
BATCH_ENV_DIR=$(_batch_detect_env_dir)

# ==============================================================================
## Temporary directories & Cleanup
# ==============================================================================

# Newline-separated list of base temporary directories created in this session.
BATCH_TMP_DIRS=""

# Guard flag ensuring cleanup signal traps are registered only once.
BATCH_CLEANUP_REGISTERED=0

# Semicolon-separated trap command registries per signal.
_BATCH_TRAP_EXIT=""
_BATCH_TRAP_INT=""
_BATCH_TRAP_TERM=""

# ==============================================================================
# _batch_apply_signal_trap <signal>
#
# Rebuilds and installs the trap string for <signal>.
# ==============================================================================
_batch_apply_signal_trap() {
  _sig="$1"
  _cmds=""
  case "$_sig" in
    EXIT) _cmds="$_BATCH_TRAP_EXIT" ;;
    INT)  _cmds="$_BATCH_TRAP_INT" ;;
    TERM) _cmds="$_BATCH_TRAP_TERM" ;;
    *)
      printf '%s\n' "_batch_apply_signal_trap: unsupported signal: $_sig" >&2
      unset _sig _cmds
      return 1
      ;;
  esac

  if [ -z "$_cmds" ]; then
    trap - "$_sig"
  else
    trap -- "$_cmds" "$_sig"
  fi
  unset _sig _cmds
}

# ==============================================================================
# trap_add <command> [signal] [mode]
#
# Safely prepends or appends a command to a signal trap without `eval` on `trap -p`.
# ==============================================================================
trap_add() {
  _new_cmd="${1:?trap_add: command string is required}"
  _signal="${2:-EXIT}"
  _mode="${3:-prepend}"

  case "$_mode" in
    prepend|append) ;;
    *)
      printf '%s\n' "trap_add: invalid mode '$_mode' (expected 'prepend' or 'append')" >&2
      unset _new_cmd _signal _mode
      return 1
      ;;
  esac

  case "$_signal" in
    EXIT)
      if [ -z "$_BATCH_TRAP_EXIT" ]; then
        _BATCH_TRAP_EXIT="$_new_cmd"
      elif [ "$_mode" = "append" ]; then
        _BATCH_TRAP_EXIT="${_BATCH_TRAP_EXIT}; ${_new_cmd}"
      else
        _BATCH_TRAP_EXIT="${_new_cmd}; ${_BATCH_TRAP_EXIT}"
      fi
      ;;
    INT)
      if [ -z "$_BATCH_TRAP_INT" ]; then
        _BATCH_TRAP_INT="$_new_cmd"
      elif [ "$_mode" = "append" ]; then
        _BATCH_TRAP_INT="${_BATCH_TRAP_INT}; ${_new_cmd}"
      else
        _BATCH_TRAP_INT="${_new_cmd}; ${_BATCH_TRAP_INT}"
      fi
      ;;
    TERM)
      if [ -z "$_BATCH_TRAP_TERM" ]; then
        _BATCH_TRAP_TERM="$_new_cmd"
      elif [ "$_mode" = "append" ]; then
        _BATCH_TRAP_TERM="${_BATCH_TRAP_TERM}; ${_new_cmd}"
      else
        _BATCH_TRAP_TERM="${_new_cmd}; ${_BATCH_TRAP_TERM}"
      fi
      ;;
    *)
      printf '%s\n' "trap_add: unsupported signal '$_signal'" >&2
      unset _new_cmd _signal _mode
      return 1
      ;;
  esac

  _batch_apply_signal_trap "$_signal"
  unset _new_cmd _signal _mode
}

# ==============================================================================
# batch_tmp_init
#
# Creates a unique root temporary directory under ${TMPDIR:-/tmp}, exports its
# path as BATCH_TMP_DIR, and registers cleanup hooks on EXIT, INT, and TERM.
# ==============================================================================
batch_tmp_init() {
  _user="${USER:-$(id -un)}"
  _date=$(LC_ALL=C date '+%Y-%b-%d')
  _base_dir=$(mktemp -d "${TMPDIR:-/tmp}/ostap-${_user}-${_date}-OSTAP-BATCH-$$-XXXXXXXX")

  if [ -z "$BATCH_TMP_DIRS" ]; then
    BATCH_TMP_DIRS="$_base_dir"
  else
    BATCH_TMP_DIRS="${BATCH_TMP_DIRS}
${_base_dir}"
  fi
  export BATCH_TMP_DIR="$_base_dir"

  if [ "$BATCH_CLEANUP_REGISTERED" -eq 0 ]; then
    trap_add "batch_cleanup_all"           EXIT
    trap_add "batch_cleanup_all; exit 130" INT
    trap_add "batch_cleanup_all; exit 143" TERM
    BATCH_CLEANUP_REGISTERED=1
  fi
  unset _user _date _base_dir
}

# ==============================================================================
# batch_make_dir [subdir_name]
#
# Creates a named subdirectory inside BATCH_TMP_DIR and prints its path.
# ==============================================================================
batch_make_dir() {
  _name="${1:-sub}"
  _target="${BATCH_TMP_DIR:?batch_tmp_init has not been called}/$_name"
  mkdir -p "$_target"
  printf '%s\n' "$_target"
  unset _name _target
}

# ==============================================================================
# batch_cleanup_all
#
# Removes all temporary directories tracked in BATCH_TMP_DIRS unless KEEP_TMP=1.
# ==============================================================================
batch_cleanup_all() {
  if [ "${KEEP_TMP:-0}" = "1" ]; then
    _joined_dirs=$(printf '%s' "$BATCH_TMP_DIRS" | tr '\n' ' ')
    printf '[cleanup] KEEP_TMP=1, preserving temporary directories: %s\n' "$_joined_dirs" >&2
    unset _joined_dirs
    return 0
  fi

  _old_ifs="$IFS"
  IFS='
'
  for _d in $BATCH_TMP_DIRS; do
    if [ -n "$_d" ] && [ -d "$_d" ]; then
      rm -rf "$_d"
    fi
  done
  IFS="$_old_ifs"
  unset _old_ifs _d
}

# ==============================================================================
## Pipeline steps
# ==============================================================================

# ==============================================================================
# step_now_ms
#
# Prints the current timestamp in milliseconds to stdout.
# ==============================================================================
step_now_ms() {
  if [ -n "${EPOCHREALTIME:-}" ]; then
    _sec="${EPOCHREALTIME%.*}"
    _frac="${EPOCHREALTIME#*.}"
    _ms=$(printf '%.3s' "$_frac")
    printf '%s%s\n' "$_sec" "$_ms"
    unset _sec _frac _ms
  elif command -v python3 >/dev/null 2>&1; then
    python3 -c 'import time; print(int(time.time() * 1000))'
  elif command -v python >/dev/null 2>&1; then
    python -c 'import time; print(int(time.time() * 1000))'
  else
    date '+%s000'
  fi
}

# ==============================================================================
# step_fmt_elapsed <start_ms> <end_ms>
#
# Formats an elapsed interval in milliseconds into "<N>ms" or "<S>.<T>s".
# ==============================================================================
step_fmt_elapsed() {
  _start_ms="$1"
  _end_ms="$2"
  _diff_ms=$(( _end_ms - _start_ms ))

  if [ "$_diff_ms" -lt 0 ]; then
    _diff_ms=0
  fi

  if [ "$_diff_ms" -lt 1000 ]; then
    printf '%dms' "$_diff_ms"
  else
    _whole=$(( _diff_ms / 1000 ))
    _tenths=$(( (_diff_ms % 1000) / 100 ))
    printf '%d.%ds' "$_whole" "$_tenths"
    unset _whole _tenths
  fi
  unset _start_ms _end_ms _diff_ms
}

# ==============================================================================
# step <title> <command> [args...]
#
# Executes a pipeline step with formatted start and completion banners on
# stderr, recording elapsed time and preserving the exact exit status.
# ==============================================================================
step() {
  _title="${1:?step: step title is required}"
  shift

  if [ "$#" -eq 0 ]; then
    printf '[step] %s: missing command\n' "$_title" >&2
    unset _title
    return 2
  fi

  _c_reset=""
  _c_start=""
  _c_ok=""
  _c_err=""
  _c_dim=""

  if [ -t 2 ] && [ -z "${NO_COLOR:-}" ] && [ "${TERM:-dumb}" != "dumb" ]; then
    _esc=$(printf '\033')
    _c_reset="${_esc}[0m"
    _c_start="${_esc}[1;36m"
    _c_ok="${_esc}[1;32m"
    _c_err="${_esc}[1;31m"
    _c_dim="${_esc}[2m"
    unset _esc
  fi

  _t_start=$(step_now_ms)

  printf '%s[step] %s%s %s-> start%s\n' \
    "$_c_start" "$_title" "$_c_reset" "$_c_dim" "$_c_reset" >&2

  _rc=0
  "$@" || _rc=$?

  _t_end=$(step_now_ms)
  _elapsed=$(step_fmt_elapsed "$_t_start" "$_t_end")

  if [ "$_rc" -eq 0 ]; then
    printf '%s[step] %s%s %s<- done (%s, exit %d)%s\n' \
      "$_c_ok" "$_title" "$_c_reset" "$_c_dim" "$_elapsed" "$_rc" "$_c_reset" >&2
  else
    printf '%s[step] %s%s %s<- failed (%s, exit %d)%s\n' \
      "$_c_err" "$_title" "$_c_reset" "$_c_dim" "$_elapsed" "$_rc" "$_c_reset" >&2
  fi

  unset _title _c_reset _c_start _c_ok _c_err _c_dim _t_start _t_end _elapsed
  return "$_rc"
}

# ==============================================================================
## Git CLONE
# ==============================================================================

# ==============================================================================
# repo_clone [repo_url] [branch_or_tag] [dest_subdir]
# ==============================================================================
repo_clone() {
  _url="${1:-https://github.com/OstapHEP/ostap.git}"
  _ref="${2:-master}"
  _name="${3:-SOURCE}"
  _dest=$(batch_make_dir "$_name")

  if [ -n "$_ref" ]; then
    git clone --depth 1 --branch "$_ref" "$_url" "$_dest" >&2
  else
    git clone --depth 1 "$_url" "$_dest" >&2
  fi

  export BATCH_REPO_DIR="$_dest"
  printf '%s\n' "$_dest"
  unset _url _ref _name _dest
}

# ==============================================================================
## Install package from pip
# ==============================================================================

# ==============================================================================
# pip_install [pip_install_args...]
# ==============================================================================
pip_install() {
  if [ "$#" -eq 0 ]; then
    return 0
  fi

  python -m pip install --upgrade pip >/dev/null
  python -m pip install "$@"
}

# ==============================================================================
# berkeleydb_install [db_prefix]
# ==============================================================================
berkeleydb_install() {
  _db_prefix="${1:-${CONDA_PREFIX:-${BATCH_CONDA_PREFIX:-}}}"

  if [ -z "$_db_prefix" ]; then
    printf '%s\n' "berkeleydb_install: Berkeley DB prefix is not set (activate Conda or pass prefix)" >&2
    unset _db_prefix
    return 1
  fi

  if [ ! -f "${_db_prefix}/include/db.h" ]; then
    printf '%s\n' "berkeleydb_install: missing ${_db_prefix}/include/db.h (install libdb in Conda)" >&2
    unset _db_prefix
    return 1
  fi

  export BERKELEYDB_DIR="$_db_prefix"
  export BERKELEYDB_INCDIR="${_db_prefix}/include"
  export BERKELEYDB_LIBDIR="${_db_prefix}/lib"
  export YES_I_HAVE_THE_RIGHT_TO_USE_THIS_BERKELEY_DB_VERSION=1

  case ":${CPATH:-}:" in
    *":${_db_prefix}/include:"*) ;;
    *) export CPATH="${_db_prefix}/include${CPATH:+:${CPATH}}" ;;
  esac

  case ":${LIBRARY_PATH:-}:" in
    *":${_db_prefix}/lib:"*) ;;
    *) export LIBRARY_PATH="${_db_prefix}/lib${LIBRARY_PATH:+:${LIBRARY_PATH}}" ;;
  esac

  case ":${LD_LIBRARY_PATH:-}:" in
    *":${_db_prefix}/lib:"*) ;;
    *) export LD_LIBRARY_PATH="${_db_prefix}/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}" ;;
  esac

  unset _db_prefix
  python -m pip install --no-build-isolation --no-cache-dir "berkeleydb"
}

# ==============================================================================
## Conda
# ==============================================================================

# ==============================================================================
# conda_arch_url
# ==============================================================================
conda_arch_url() {
  _os=$(uname -s)
  _arch=$(uname -m)

  case "${_os}_${_arch}" in
    Linux_x86_64)  printf '%s\n' "https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh" ;;
    Linux_aarch64) printf '%s\n' "https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-aarch64.sh" ;;
    Darwin_arm64)  printf '%s\n' "https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-arm64.sh" ;;
    Darwin_x86_64) printf '%s\n' "https://repo.anaconda.com/miniconda/Miniconda3-latest-MacOSX-x86_64.sh" ;;
    *)
      printf '%s\n' "Unsupported platform: ${_os}_${_arch}" >&2
      unset _os _arch
      return 1
      ;;
  esac
  unset _os _arch
}

# ==============================================================================
# conda_yml_name <yml_file>
# ==============================================================================
conda_yml_name() {
  _yml_file="$1"
  awk '
    /^[[:space:]]*#/ || /^[[:space:]]*$/ { next }
    /^name:[[:space:]]*/ {
      sub(/^name:[[:space:]]*/, "", $0)
      sub(/[[:space:]]*#.*$/, "", $0)
      gsub(/^[[:space:]"'\'']+|[[:space:]"'\'']+$/, "", $0)
      if (length($0) > 0) {
        print $0
        exit
      }
    }
  ' "$_yml_file"
  unset _yml_file
}

# ==============================================================================
# conda_bootstrap_base
# ==============================================================================
conda_bootstrap_base() {
  unset CONDA_PREFIX CONDA_DEFAULT_ENV CONDA_PROMPT_MODIFIER CONDA_SHLVL CONDA_EXE _CE_CONDA _CE_M || true

  _prefix="${BATCH_TMP_DIR:?batch_tmp_init has not been called}/conda"
  _pkgs_dir=$(batch_make_dir "conda_pkgs")
  _condarc="${BATCH_TMP_DIR}/.condarc"
  _installer="${BATCH_TMP_DIR}/miniconda.sh"
  _remove_installer=1

  export CONDARC="$_condarc"
  export CONDA_PKGS_DIRS="$_pkgs_dir"
  export CONDA_ALWAYS_YES=true

  if [ -n "${MINICONDA_INSTALLER:-}" ]; then
    if [ ! -f "$MINICONDA_INSTALLER" ]; then
      printf '%s\n' "conda_bootstrap_base: MINICONDA_INSTALLER not found: $MINICONDA_INSTALLER" >&2
      unset _prefix _pkgs_dir _condarc _installer _remove_installer
      return 1
    fi
    _installer="$MINICONDA_INSTALLER"
    _remove_installer=0
  else
    _url=$(conda_arch_url)
    curl -fsSL "$_url" -o "$_installer"
    unset _url
  fi

  bash "$_installer" -b -p "$_prefix" >/dev/null
  if [ "$_remove_installer" -eq 1 ]; then
    rm -f "$_installer"
  fi

  # shellcheck disable=SC1091
  . "$_prefix/etc/profile.d/conda.sh"

  set +u
  conda config --file "$_condarc" --set auto_activate false
  conda config --file "$_condarc" --remove-key channels >/dev/null 2>&1 || true
  conda config --file "$_condarc" --add channels conda-forge
  conda config --file "$_condarc" --set channel_priority strict
  conda config --file "$_condarc" --set plugins.conda_pypi_pip_warning false
  set -u

  if conda tos --help >/dev/null 2>&1; then
    set +u
    conda tos accept --override-channels --channel "https://repo.anaconda.com/pkgs/main" >/dev/null 2>&1 || true
    conda tos accept --override-channels --channel "https://repo.anaconda.com/pkgs/r" >/dev/null 2>&1 || true
    set -u
  fi

  export BATCH_CONDA_PREFIX="$_prefix"
  unset _prefix _pkgs_dir _condarc _installer _remove_installer
}

# ==============================================================================
# conda_install_tmp [env_name] [extra_conda_pkgs...]
# ==============================================================================
conda_install_tmp() {
  _env_name="${1:-batchenv}"
  if [ "$#" -ge 1 ]; then
    shift
  fi

  conda_bootstrap_base

  set +u
  conda create -y -n "$_env_name" "$@"
  conda activate     "$_env_name"
  conda list      -n "$_env_name"
  set -u

  export BATCH_CONDA_ENV="$_env_name"
  unset _env_name
}

# ==============================================================================
# conda_install_yml <yml_file> [env_name] [extra_conda_pkgs...]
# ==============================================================================
conda_install_yml() {
  _yml_file="${1:?conda_install_yml: path to environment.yml is required}"
  _env_name="${2:-}"
  if [ "$#" -ge 2 ]; then
    shift 2
  elif [ "$#" -eq 1 ]; then
    shift 1
  fi

  if [ ! -f "$_yml_file" ]; then
    printf '%s\n' "conda_install_yml: file not found: $_yml_file" >&2
    unset _yml_file _env_name
    return 1
  fi

  if [ -z "$_env_name" ]; then
    _env_name=$(conda_yml_name "$_yml_file")
    _env_name="${_env_name:-workenv}"
  fi

  conda_bootstrap_base

  set +u
  conda env create -y -f "$_yml_file" -n "$_env_name"
  conda activate                        "$_env_name"
  if [ "$#" -gt 0 ]; then
    conda install -y "$@" >/dev/null
  fi
  conda list -n "$_env_name"
  set -u

  export BATCH_CONDA_ENV="$_env_name"
  unset _yml_file _env_name
}

# Automatically initialize the temporary workspace and register cleanup traps.
batch_tmp_init

# ============================================================================
##                                                                     The END
# ============================================================================  
