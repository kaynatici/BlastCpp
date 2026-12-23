#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

echo "=== Running blastcpp CI check ==="
echo "Project Root: ${ROOT_DIR}"

run_build_and_test() {
    local COMPILER_NAME="$1"
    local CXX_COMPILER="$2"
    local BUILD_DIR="/tmp/blastcpp-build-${COMPILER_NAME}"

    echo ""
    echo "=========================================================="
    echo "Testing with ${COMPILER_NAME} (${CXX_COMPILER})"
    echo "=========================================================="

    if ! command -v "${CXX_COMPILER}" &> /dev/null; then
        echo "Warning: ${CXX_COMPILER} not found. Skipping ${COMPILER_NAME} build."
        return 0
    fi

    rm -rf "${BUILD_DIR}"
    cmake -B "${BUILD_DIR}" -S "${ROOT_DIR}" \
        -DCMAKE_CXX_COMPILER="${CXX_COMPILER}" \
        -DCMAKE_BUILD_TYPE=Debug

    cmake --build "${BUILD_DIR}" --parallel "$(nproc 2>/dev/null || echo 2)"

    echo "Running tests for ${COMPILER_NAME}..."
    ctest --test-dir "${BUILD_DIR}" --output-on-failure
}

# Test with GCC
run_build_and_test "gcc" "g++"

# Test with Clang
run_build_and_test "clang" "clang++"

echo ""
echo "=== All checks completed successfully! ==="
