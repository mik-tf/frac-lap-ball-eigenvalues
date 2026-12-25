#!/bin/sh
# usage: run_certifier.sh OUT [-O0|-O2]   builds certify.c, runs it in two processes, writes OUT
set -e
here=$(cd "$(dirname "$0")" && pwd); out=$1; opt=${2:--O2}; bin=$out.bin
gcc -std=c99 -Wall -Wextra -frounding-math -fno-fast-math -ffp-contract=off -mno-fma -fno-builtin \
    -msse2 -mfpmath=sse "$opt" "$here/certify.c" -o "$bin"
"$bin" 2 1 9 > "$out.a" & p=$!
q=0; "$bin" 2 10 12 > "$out.b" || q=1
"$bin" 3 > "$out.c" || q=1
wait $p || q=1
sed '/^\[2\]/q' "$out.c" > "$out"; cat "$out.a" "$out.b" >> "$out"; sed '1,/^\[2\]/d' "$out.c" >> "$out"
rm "${out:?}.a" "${out:?}.b" "${out:?}.c"
[ $q = 0 ] && echo "ALL CERTIFIED" >> "$out" || { echo "NOT CERTIFIED" >> "$out"; exit 1; }
