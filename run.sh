#!/bin/bash
if [ $# -lt 1 ]; then
    echo "Usage: $0 <aiger-file> [thread_num] [mode]"
    exit 1
fi

THREADS="${2:-25}"
MODE="${3:-1}"

set -e

./build/bin/HydraCEC "$1" "$THREADS" "$MODE"
