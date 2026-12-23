#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
dir="$(mktemp -d)"
trap 'rm -rf "$dir"' EXIT
# The biggest matrices already have over one million rows plus columns.
# Refresh the queues after a further million pushes.
sed 's/nq >= 1000000)/nq >= 1000000 + int(col.size()+degree.size()))/' \
    regular/pivot.hpp > "$dir/pivot.hpp"
"${CXX:-c++}" -O3 -std=c++20 -Wall -Wextra -I "$dir" cube-support.cpp -o "$dir/replay"
"$dir/replay"
