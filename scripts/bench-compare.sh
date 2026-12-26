#!/usr/bin/env bash
# Compare instruction counts between a base revision and the working tree.
#
# Usage: scripts/bench-compare.sh [BASE_REF]   (default: origin/main)
#
# Needs valgrind. Both library versions run the working tree's benchmarks, so
# a benchmark added alongside a change still has something to compare against.
set -euo pipefail

root=$(git rev-parse --show-toplevel)
base_sha=$(git rev-parse --verify "${1:-origin/main}^{commit}")
crate=benches/callgrind
target=${CARGO_TARGET_DIR:-$root/target}/callgrind
# Absolute, since the benchmarks run from another directory.
mkdir -p "$target"
target=$(cd "$target" && pwd)
export BENCH_EXAMPLES_DIR=$root/examples

# The runner has to be the same version as the library.
version=$(awk '/^name = "gungraun"$/ { getline; gsub(/[^0-9.]/, ""); print }' "$root/$crate/Cargo.lock")
export GUNGRAUN_RUNNER=$target/runner-$version/bin/gungraun-runner
if [[ ! -x $GUNGRAUN_RUNNER ]]; then
  cargo install --quiet --locked --root "$target/runner-$version" gungraun-runner --version "=$version" >&2
fi

# Separate target directories: in a shared one, cargo can mistake one tree's
# build for the other's.
run() {
  local tree=$1 build=$2
  shift 2
  (cd "$tree/$crate" && CARGO_TARGET_DIR=$target/$build cargo bench --quiet --bench scan -- --home="$target/results" "$@")
}

base_tree=$(mktemp -d)
trap 'git -C "$root" worktree remove --force "$base_tree"' EXIT
git -C "$root" worktree add --quiet --detach "$base_tree" "$base_sha"
rm -rf "${base_tree:?}/$crate" "$target/results"
mkdir -p "$base_tree/$crate"
cp -R "$root/$crate/." "$base_tree/$crate"

echo "Benchmarking base ${base_sha:0:7}" >&2
run "$base_tree" base --save-baseline=base >&2
echo "Benchmarking the working tree" >&2
run "$root" head --baseline=base
