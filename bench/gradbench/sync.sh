#!/usr/bin/env bash
# Copy the aad GradBench tool into the pinned GradBench checkout (third_party/gradbench/tools/aad).
# The copy is generated: edit bench/gradbench/aad/ and the library, then re-run this script.
# include/aad/            <- the library headers (include/aad/*.hpp)
# include/src/forward/gradbench/, include/src/adjoint/  <- from Session A3, the Tier A sources
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
dst="$repo/third_party/gradbench/tools/aad"
[ -d "$repo/third_party/gradbench/tools" ] || { echo "sync.sh: third_party/gradbench missing (git submodule update --init)" >&2; exit 1; }
rm -rf -- "$dst"
mkdir -p "$dst/include"
cp -r "$repo/bench/gradbench/aad/." "$dst/"
cp -r "$repo/include/aad" "$dst/include/aad"
echo "synced $dst"
