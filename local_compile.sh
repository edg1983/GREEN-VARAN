#!/usr/bin/env bash
set -euo pipefail

# Build Rust release binaries (greenvaran and greendb_query) with statically
# linked bundled htslib, zlib-ng, bzip2, lzma, and sqlite3, and place them in
# the bin/ directory.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

# Ensure cargo is on PATH (fall back to the shared HPC installation if present)
if ! command -v cargo >/dev/null 2>&1; then
    if [[ -d "/ssu/gassu/software/cargo/bin" ]]; then
        export PATH="/ssu/gassu/software/cargo/bin:${PATH}"
    else
        echo "Error: cargo not found in PATH." >&2
        exit 1
    fi
fi

# Auto-detect LIBCLANG_PATH for hts-sys bindgen if not already provided
if [[ -z "${LIBCLANG_PATH:-}" ]]; then
    while IFS= read -r candidate; do
        if compgen -G "${candidate}/libclang.so*" >/dev/null 2>&1; then
            export LIBCLANG_PATH="${candidate}"
            break
        fi
    done < <(ls -d /usr/lib64/llvm*/lib /usr/lib/llvm-*/lib 2>/dev/null | sort -Vr)
fi

# Expose GCC's built-in headers (stddef.h, limits.h) to bindgen/libclang
if command -v gcc >/dev/null 2>&1; then
    STDDEF_PATH="$(gcc -print-file-name=include/stddef.h 2>/dev/null || true)"
    if [[ -n "${STDDEF_PATH}" && -f "${STDDEF_PATH}" ]]; then
        GCC_INC="$(dirname "${STDDEF_PATH}")"
        EXTRA_INC="-isystem ${GCC_INC}"
        if [[ -d "${GCC_INC}-fixed" ]]; then
            EXTRA_INC="${EXTRA_INC} -isystem ${GCC_INC}-fixed"
        fi
        if [[ -n "${BINDGEN_EXTRA_CLANG_ARGS:-}" ]]; then
            export BINDGEN_EXTRA_CLANG_ARGS="${BINDGEN_EXTRA_CLANG_ARGS} ${EXTRA_INC}"
        else
            export BINDGEN_EXTRA_CLANG_ARGS="${EXTRA_INC}"
        fi
    fi
fi

echo "Building GREEN-VARAN release binaries..."
HTS_STATIC=1 cargo build --release --features static

BIN_DIR="${SCRIPT_DIR}/bin"
mkdir -p "${BIN_DIR}"
install -m 755 "${SCRIPT_DIR}/target/release/greenvaran" "${BIN_DIR}/greenvaran"
install -m 755 "${SCRIPT_DIR}/target/release/greendb_query" "${BIN_DIR}/greendb_query"

echo "Installed binaries into ${BIN_DIR}:"
ls -lh "${BIN_DIR}/greenvaran" "${BIN_DIR}/greendb_query"
"${BIN_DIR}/greenvaran" version
