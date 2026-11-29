
cmake_minimum_required(VERSION 3.16)
include(GNUInstallDirs)

set(BATCH_ENV_DIR "${CMAKE_CURRENT_SOURCE_DIR}")
set(ARCHIVE_FILE "${CMAKE_CURRENT_BINARY_DIR}/batch-env.tar.gz")
set(BUNDLE_SCRIPT "${CMAKE_CURRENT_BINARY_DIR}/ostap-batch-env.sh")
set(WRAPPER_IN "${CMAKE_CURRENT_BINARY_DIR}/wrapper.sh.in")
set(PACK_SCRIPT "${CMAKE_CURRENT_BINARY_DIR}/pack_bundle.cmake")

# Track all scripts so the bundle rebuilds whenever any module changes
file(GLOB_RECURSE BATCH_ENV_FILES CONFIGURE_DEPENDS
    "${BATCH_ENV_DIR}/batch.sh"
    "${BATCH_ENV_DIR}/modules/*.sh"
)

# Self-extracting wrapper template (must be invoked via: source ./batch-env-bundle.sh)
set(WRAPPER_TEMPLATE [=[#!/usr/bin/env bash
# Usage: source ./batch-env-bundle.sh

__be_tmp=$(mktemp -d -t "ostap-${USER:-$(id -un)}-$(LC_ALL=C date '+%Y-%b-%d')-OSTAP-BATCH-$$-XXXXXXXX")
__be_line=$(awk '/^__ARCHIVE_BELOW__$/ {print NR + 1; exit 0;}' "${BASH_SOURCE[0]}")

tail -n +"${__be_line}" "${BASH_SOURCE[0]}" | base64 -d | tar -xz -C "${__be_tmp}"

__be_prev_pwd="$PWD"
cd "${__be_tmp}" && source "./batch.sh"
__be_rc=$?
cd "${__be_prev_pwd}" || true

# Remove the temporary directory
rm -rf "${__be_tmp}"


unset __be_tmp __be_line __be_prev_pwd
return "${__be_rc}" 2>/dev/null || exit "${__be_rc}"
]=])

file(WRITE "${WRAPPER_IN}" "${WRAPPER_TEMPLATE}")

# Helper CMake script to encode the archive in base64 and append it to the wrapper
file(WRITE "${PACK_SCRIPT}" [=[
if(NOT DEFINED ARCHIVE_FILE OR NOT DEFINED WRAPPER_IN OR NOT DEFINED BUNDLE_SCRIPT)
    message(FATAL_ERROR "ARCHIVE_FILE, WRAPPER_IN, and BUNDLE_SCRIPT must be passed via -D")
endif()

execute_process(
    COMMAND base64 -w 0 "${ARCHIVE_FILE}"
    OUTPUT_VARIABLE ARCHIVE_B64
    RESULT_VARIABLE B64_RES
)
if(NOT B64_RES EQUAL 0)
    # Fallback for BSD/macOS base64 without the -w flag
    execute_process(
        COMMAND base64 -i "${ARCHIVE_FILE}"
        OUTPUT_VARIABLE ARCHIVE_B64_LINES
        RESULT_VARIABLE B64_RES
    )
    string(REPLACE "\n" "" ARCHIVE_B64 "${ARCHIVE_B64_LINES}")
endif()

file(READ "${WRAPPER_IN}" WRAPPER_CONTENT)
file(WRITE "${BUNDLE_SCRIPT}" "${WRAPPER_CONTENT}__ARCHIVE_BELOW__\n${ARCHIVE_B64}\n")
]=])

# Pack batch.sh and modules into a tarball and generate the self-extracting script
add_custom_command(
    OUTPUT "${BUNDLE_SCRIPT}"
    COMMAND ${CMAKE_COMMAND} -E tar "czf" "${ARCHIVE_FILE}" --format=gnutar -- batch.sh modules
    COMMAND ${CMAKE_COMMAND}
        -DARCHIVE_FILE=${ARCHIVE_FILE}
        -DWRAPPER_IN=${WRAPPER_IN}
        -DBUNDLE_SCRIPT=${BUNDLE_SCRIPT}
        -P "${PACK_SCRIPT}"
    COMMAND chmod +x "${BUNDLE_SCRIPT}"
    WORKING_DIRECTORY "${BATCH_ENV_DIR}"
    DEPENDS ${BATCH_ENV_FILES} "${WRAPPER_IN}" "${PACK_SCRIPT}"
    COMMENT "Packing batch-env into a self-extracting script"
    VERBATIM
)

add_custom_target(batch_env_bundle ALL DEPENDS "${BUNDLE_SCRIPT}")

# Install the generated bundle script with executable permissions
install(
    PROGRAMS "${BUNDLE_SCRIPT}"
    DESTINATION "${CMAKE_INSTALL_BINDIR}"
)
