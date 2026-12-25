#!/bin/sh
# Verifies SHA256SUMS, rebuilds and reruns the certifier at -O0 and -O2, compares with expected_output.txt,
# audits the binary, runs the mpmath cross-check and compares it with expected_crosscheck.txt.
# Stops at the first check that fails. Two processes, about two and a half minutes.
set -e
cd "$(dirname "$0")"; mkdir -p build
sha256sum -c --quiet SHA256SUMS
echo "checksums OK"
for o in O0 O2; do ./run_certifier.sh build/$o.txt -$o; done
cmp build/O0.txt build/O2.txt
cmp build/O2.txt expected_output.txt
echo "-O0, -O2 and expected output identical"
for o in O0 O2; do
    objdump -d build/$o.txt.bin > build/dis.txt
    grep -q '<main>:' build/dis.txt
    ops="FMA $(grep -cE 'vfn?m(add|sub)' build/dis.txt || true), sqrt $(grep -ciE '\bv?sqrt[sp][sd]|fsqrt' build/dis.txt || true), x87 $(grep -cE '\bf(ld|st|add|mul|div|sub)[a-z]*\b' build/dis.txt || true), libm $(ldd build/$o.txt.bin | grep -c libm || true)"
    echo "-$o: $ops"
    [ "$ops" = "FMA 0, sqrt 0, x87 0, libm 0" ]
done
grep 'ALL CERTIFIED' build/O2.txt
OMP_NUM_THREADS=1 python3 crosscheck.py build/O2.txt > build/crosscheck.txt
cat build/crosscheck.txt
cmp build/crosscheck.txt expected_crosscheck.txt
echo "cross-check output identical"
rm -r ./build
