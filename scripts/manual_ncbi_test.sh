#!/bin/bash
set -e

if [ "$ENABLE_MANUAL_NCBI_TEST" != "1" ]; then
    echo "Error: ENABLE_MANUAL_NCBI_TEST=1 is required to execute manual NCBI test."
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR/.."

./build/manual_ncbi_runner
