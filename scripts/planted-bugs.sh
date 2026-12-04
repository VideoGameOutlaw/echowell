#!/bin/sh
# Plants one known bug at a time in a scratch copy of the source and checks
# that the test suite fails for each. POSIX sh; run from any directory.
set -u
here=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d "${TMPDIR:-/tmp}/echowell-planted.XXXXXX")
trap 'rm -rf "$work"' EXIT INT TERM
# Never build into the caller's own target directory: the planted binaries
# would replace the real ones there.
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:+$CARGO_TARGET_DIR/planted-bugs}"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$work/target}"

# name|file|perl substitution
bugs='image source mirrored with the wrong sign|src/room.rs|s/p - self.normal \* \(2.0 \* self.height\(p\)\)/p + self.normal * (2.0 * self.height(p))/
BVH leaf skips its first triangle|src/bvh.rs|s/for k in first..first \+ node.count as usize/for k in first + 1..first + node.count as usize/
Schroeder integration runs forwards|src/analysis.rs|s/for i in \(0..energy.len\(\)\).rev\(\)/for i in 0..energy.len()/
air absorption in dB used as nepers|src/air.rs|s/alpha_db_per_m\(f, air\) \* LN10 \/ 10.0/alpha_db_per_m(f, air)/
Eyring with log10 instead of ln|src/analysis.rs|s/-area \* ln\(1.0 - alpha\) \+/-area * log10(1.0 - alpha) +/
reflection keeps a instead of 1 - a|src/raytrace.rs|s/e \*= 1.0 - a;/e *= a;/
diffuse reflection uniform instead of Lambert|src/rng.rs|s/let w = \(1.0 - s\).sqrt\(\);/let w = 1.0 - s;/
hybrid skips one order too few|src/raytrace.rs|s/if k <= skip\)/if k < skip)/
diffuse rain without the cosine|src/raytrace.rs|s/e \* cos \/ \(PI \* d \* d\)/e \/ (PI * d * d)/'

echo "$bugs" | {
  caught=0
  total=0
  while IFS='|' read -r name file expr; do
    [ -n "$name" ] || continue
    total=$((total + 1))
    rm -rf "$work/src" "$work/tests" "$work/examples" "$work/wasm"
    cp -R "$here/src" "$here/tests" "$here/examples" "$here/wasm" "$here/Cargo.toml" "$work/"
    [ -f "$here/Cargo.lock" ] && cp "$here/Cargo.lock" "$work/"
    before=$(cksum < "$work/$file")
    perl -0pi -e "$expr" "$work/$file"
    if [ "$before" = "$(cksum < "$work/$file")" ]; then
      echo "NOT APPLIED  $name"
      continue
    fi
    if (cd "$work" && cargo test -q --release -p echowell >/dev/null 2>&1); then
      echo "MISSED       $name"
    else
      echo "caught       $name"
      caught=$((caught + 1))
    fi
  done
  echo "$caught of $total planted bugs caught"
  [ "$caught" -eq "$total" ]
}
