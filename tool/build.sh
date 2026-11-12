#!/bin/bash
# Compile the assembler into bin/asm (run once by the benchmark, offline).
set -euo pipefail
DIR="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$DIR/bin"
g++ -O3 -std=c++17 -pthread -Wall -o "$DIR/bin/asm" "$DIR/src/asm.cpp"
