#!/bin/sh
# Re-checks the witness values with two independent implementations.
#   ./verify.sh PATH_TO_COLLECTION_CLONE
# PATH_TO_COLLECTION_CLONE is a local clone of https://github.com/dronperminov/FastMatrixMultiplication
# (commit acc86862eef69fc63df4fdbf93be3dc3d5bf0b0c); this script only reads seven scheme files from it.
# Needs Python 3 with sympy (implementation B) and numpy (tangent step).  SKIP_TANGENT=1 skips the last step.
set -u
cd "$(dirname "$0")" || exit 1
[ $# -ge 1 ] || { echo "usage: ./verify.sh PATH_TO_COLLECTION_CLONE"; exit 1; }
C=$1; PY=${PYTHON:-python3}; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p build; fail=0
bad() { echo "FAIL: $1"; fail=1; }
sha() { if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
want() { got=$(sha "$C/$1"); [ "$got" = "$2" ] && echo "sha256 ok: $1" || bad "sha256 mismatch for $1 (got $got)"; }

echo "== 1. sha256 of the third-party input files"
want schemes/known/tensor/3x4x7_tensor.mpl     c2ae429b5bfbcfe451a52ccb018a19d10745eb4b53f52268fae4f715360825c7
want schemes/known/tensor/3x3x6_tensor.mpl     3e79357c5d2540e5c54c2a5f484f17009f70799b10bd45ed8e4bf893b5e223ab
want schemes/known/tensor/3x3x8_tensor.mpl     732cd97ab5668e27d72df6c285be4cd5dc23189d0a708fbbae37420bd791e2eb
want schemes/known/tensor/2x4x5_tensor.mpl     e03c7743a60f53ae21a3413af4a5f019600a12befc8ed22ffdf2baa8b0f7dd4b
want schemes/known/avivorly/2x8x8_m96_Q.json   ed5d78fe4dcad70f9583c2a5ee7fecd77d10c6124f5442ad1a88d98d593b0ca8
want schemes/results/Q/4x4x8_m95_Q.json        b06133737f6e00ce8e8371892a2274617e54b4e50dfe9fe4f52f9ddad332ebc6
want schemes/known/avivorly/2x6x7_m65_Z.json   3a1cc0738e0cb5d1ddd1e42754e08102977c05e95b85beae7ae3a4156679c413

echo "== 2. implementation A (Fractions, matrix products)"
$PY src/witness_matrix.py "$C" witnesses.txt schemes/known/avivorly/2x6x7_m65_Z.json > build/A.txt || bad "implementation A crashed"
cat build/A.txt
echo "== 3. implementation B (sympy, index sums)"
$PY src/witness_index.py "$C" witnesses.txt > build/B.txt || bad "implementation B crashed"
cat build/B.txt

echo "== 4. comparison"
grep -v '^control' build/A.txt > build/A_cmp.txt
cmp -s build/A_cmp.txt build/B.txt && echo "A and B agree on every witness line" || bad "A and B differ"
[ "$(grep -c 'valid: yes .*NOT an integer' build/B.txt)" = 6 ] && echo "6 of 6 witnesses: scheme valid, value not an integer" || bad "expected 6 non-integer witnesses on valid schemes"
[ "$(cat build/A.txt build/B.txt | grep -c '^self-test.*valid: NO')" = 2 ] && echo "negative control: both validity checks reject a changed scheme" || bad "self-test"
grep -q '^control .* 0 of 65 .* 0 of 2080 .* 0 of 2080' build/A.txt && echo "integer control scheme: every tested invariant is an integer" || bad "integer control"

if [ "${SKIP_TANGENT:-0}" = 1 ]; then echo "== 5. tangent step SKIPPED"; else
  echo "== 5. tangent dimensions (single implementation, one prime; about 1-2 minutes)"
  $PY src/tangent.py "$C" > build/T.txt || bad "tangent step crashed"
  cat build/T.txt
  grep -q '^2x4x5.* dimension 112; trivial symmetries 107; difference 5$' build/T.txt || bad "tangent 2x4x5"
  grep -q '^3x3x6.* dimension 131; trivial symmetries 132; difference -1$' build/T.txt || bad "tangent 3x3x6"
  grep -q '^3x4x7.* dimension 198; trivial symmetries 198; difference 0$' build/T.txt || bad "tangent 3x4x7"
fi
[ $fail -eq 0 ] && { echo "RESULT: ALL CHECKS PASSED"; exit 0; } || { echo "RESULT: FAILED"; exit 1; }
