#!/usr/bin/env bash
# Copy the aad GradBench tool into the pinned GradBench checkout (third_party/gradbench/tools/aad).
# The copy is generated: edit bench/gradbench/aad/ and the library, then re-run this script.
# include/aad/            <- the library headers (include/aad/*.hpp)
# include/src/forward/gradbench/  <- the Tier A forward functions (Session A2)
# include/src/adjoint/            <- the Tier A adjoints (Session A3)
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
dst="$repo/third_party/gradbench/tools/aad"
[ -d "$repo/third_party/gradbench/tools" ] || { echo "sync.sh: third_party/gradbench missing (git submodule update --init)" >&2; exit 1; }
rm -rf -- "$dst"
mkdir -p "$dst/include"
cp -r "$repo/bench/gradbench/aad/." "$dst/"
cp -r "$repo/include/aad" "$dst/include/aad"
mkdir -p "$dst/include/src/forward"
cp -r "$repo/src/forward/gradbench" "$dst/include/src/forward/gradbench"
mkdir -p "$dst/include/src/adjoint"
for f in "$repo"/src/forward/gradbench/*.hpp; do       # the Tier A adjoints that exist
  a="$repo/src/adjoint/$(basename "$f" .hpp)_adj.hpp"
  if [ -e "$a" ]; then cp "$a" "$dst/include/src/adjoint/"; fi
done
echo "synced $dst"
