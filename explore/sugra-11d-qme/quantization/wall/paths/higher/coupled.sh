#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
out="$(mktemp -d)"
trap 'rm -rf "$out"' EXIT
"${CXX:-c++}" -std=c++17 -O3 -Wall -Werror coupled.cpp -o "$out/coupled"
"$out/coupled" "$@"
