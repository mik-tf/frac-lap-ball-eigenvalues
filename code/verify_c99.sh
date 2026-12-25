#!/usr/bin/env bash
# Build and verify certify.c at -O2 and -O0 with strict zero-libm flags,
# check assembly and linkage, verify -O0 == -O2 byte identity, and print O2 output.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BUILD_DIR="${1:-$SCRIPT_DIR/build_bin}"
mkdir -p "$BUILD_DIR"

CFLAGS="-std=c99 -Wall -Wextra -frounding-math -fno-fast-math -ffp-contract=off -mno-fma -fno-builtin -msse2 -mfpmath=sse"
"$SCRIPT_DIR/run_certifier.sh" "$BUILD_DIR/O2.txt" -O2 >&2
"$SCRIPT_DIR/run_certifier.sh" "$BUILD_DIR/O0.txt" -O0 >&2

for o in O2 O0; do
    objdump -d "$BUILD_DIR/$o.txt.bin" > "$BUILD_DIR/$o.dis"
    grep -q '<main>:' "$BUILD_DIR/$o.dis"
    fma=$(grep -cE 'vfn?m(add|sub)' "$BUILD_DIR/$o.dis" || true)
    sq=$(grep -ciE '\bv?sqrt[sp][sd]|fsqrt' "$BUILD_DIR/$o.dis" || true)
    x87=$(grep -cE '\bf(ld|st|add|mul|div|sub)[a-z]*\b' "$BUILD_DIR/$o.dis" || true)
    libm=$(ldd "$BUILD_DIR/$o.txt.bin" | grep -c libm || true)
    if [ "$fma" -ne 0 ] || [ "$sq" -ne 0 ] || [ "$x87" -ne 0 ] || [ "$libm" -ne 0 ]; then
        echo "FAIL: -$o forbidden ops: FMA=$fma sqrt=$sq x87=$x87 libm=$libm" >&2
        exit 1
    fi
done

cmp "$BUILD_DIR/O0.txt" "$BUILD_DIR/O2.txt" >&2
sha_o0=$(sha256sum "$BUILD_DIR/O0.txt" | awk '{print $1}')
sha_o2=$(sha256sum "$BUILD_DIR/O2.txt" | awk '{print $1}')
if [ "$sha_o0" != "$sha_o2" ]; then
    echo "FAIL: SHA-256 mismatch -O0=$sha_o0 -O2=$sha_o2" >&2
    exit 1
fi
cat "$BUILD_DIR/O2.txt"
