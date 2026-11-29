# ============================================================================
# modules/step.sh
#
# Provides the `step` pipeline execution wrapper and internal timing helpers.
# Prints formatted start/end progress markers, wall-clock duration, and exit
# codes to stderr while keeping stdout completely clean for command
# substitutions (e.g., `dir=$(step "Clone repository" repo_clone ...)`).
# ============================================================================

# Guard against multiple inclusions within the same shell session.
if [[ -n "${_OSTAP_BATCH_MOD_STEP_LOADED:-}" ]]; then
  return 0
fi
_OSTAP_BATCH_MOD_STEP_LOADED=1

# ============================================================================
# step_now_ms
#
# Prints the current monotonic/wall-clock timestamp in milliseconds to stdout.
# Uses the built-in `EPOCHREALTIME` variable (Bash 5.0+) for sub-second
# resolution without spawning external subprocesses (`date`, `python`, etc.),
# and falls back to integer `SECONDS` on older Bash versions.
# ============================================================================
step_now_ms() {
  if [[ -n "${EPOCHREALTIME:-}" ]]; then
    # EPOCHREALTIME has the format "<seconds>.<6-digit microseconds>".
    local sec="${EPOCHREALTIME%.*}"
    local frac="${EPOCHREALTIME#*.}"
    printf '%s%s\n' "$sec" "${frac:0:3}"
  else
    printf '%d000\n' "$SECONDS"
  fi
}

# ============================================================================
# step_fmt_elapsed <start_ms> <end_ms>
#
# Formats an elapsed interval in milliseconds into a compact human-readable
# string printed to stdout:
#   - "<N>ms"   for durations shorter than 1 second (e.g., "340ms")
#   - "<S>.<T>s" for durations of 1 second or longer (e.g., "12.4s")
#
# Arguments:
#   $1 - Start timestamp in milliseconds.
#   $2 - End timestamp in milliseconds.
# ============================================================================
step_fmt_elapsed() {
  local start_ms="$1"
  local end_ms="$2"
  local diff_ms=$(( end_ms - start_ms ))

  # Clamp negative deltas in case the system wall clock steps backward.
  (( diff_ms < 0 )) && diff_ms=0

  if (( diff_ms < 1000 )); then
    printf '%dms' "$diff_ms"
  else
    local whole=$(( diff_ms / 1000 ))
    local tenths=$(( (diff_ms % 1000) / 100 ))
    printf '%d.%ds' "$whole" "$tenths"
  fi
}

# ============================================================================
# step <title> <command> [args...]
#
# Executes a pipeline step with formatted start and completion banners on
# stderr, recording elapsed execution time and preserving the exact exit
# status of the wrapped command.
#
# Behavior & Guarantees:
#   - Stream separation: All diagnostic output is sent to stderr (fd 2) so
#     callers can safely capture stdout via `out=$(step "Label" func args...)`.
#   - TTY-aware colorization: ANSI escape codes are emitted only when stderr
#     is attached to a terminal (`-t 2`), `NO_COLOR` is unset/empty, and
#     `TERM` is not "dumb", keeping batch log files free of escape sequences.
#   - Exit-code transparency: Returns the exact exit code of `<command>`,
#     or 2 if `<command>` is omitted.
#
# Arguments:
#   $1 - Human-readable label describing the step (must be non-empty).
#   $@ - Command (function, builtin, or external executable) and its arguments.
# ============================================================================
step() {
  local title="${1:?step: step title is required}"
  shift

  if (( $# == 0 )); then
    printf '[step] %s: missing command\n' "$title" >&2
    return 2
  fi

  # Enable ANSI colors only when stderr is an interactive terminal and color
  # output has not been explicitly disabled via NO_COLOR or TERM=dumb.
  local c_reset="" c_start="" c_ok="" c_err="" c_dim=""
  if [[ -t 2 && -z "${NO_COLOR:-}" && "${TERM:-dumb}" != "dumb" ]]; then
    c_reset=$'\033[0m'
    c_start=$'\033[1;36m'  # Bold cyan for step start
    c_ok=$'\033[1;32m'     # Bold green for zero exit status
    c_err=$'\033[1;31m'    # Bold red for non-zero exit status
    c_dim=$'\033[2m'       # Dim text for metadata (arrows, elapsed time, rc)
  fi

  local t_start t_end elapsed
  t_start=$(step_now_ms)

  printf '%s[step] %s%s %s-> start%s\n' \
    "$c_start" "$title" "$c_reset" "$c_dim" "$c_reset" >&2

  # Run the command directly without `&&`/`||` chaining so `set -e` semantics
  # remain intact while allowing us to capture `rc` when `set -e` is off.
  local rc=0
  "$@"
  rc=$?

  t_end=$(step_now_ms)
  elapsed=$(step_fmt_elapsed "$t_start" "$t_end")

  if (( rc == 0 )); then
    printf '%s[step] %s%s %s<- done (%s, exit %d)%s\n' \
      "$c_ok" "$title" "$c_reset" "$c_dim" "$elapsed" "$rc" "$c_reset" >&2
  else
    printf '%s[step] %s%s %s<- failed (%s, exit %d)%s\n' \
      "$c_err" "$title" "$c_reset" "$c_dim" "$elapsed" "$rc" "$c_reset" >&2
  fi

  return "$rc"
}
# ============================================================================
##                                                                     The END
# ============================================================================


