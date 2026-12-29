import sys, os, importlib.util
spec = importlib.util.spec_from_file_location('wb', 'public-repos/fmm-integer-gauge/src/witness_index.py')
src = open('public-repos/fmm-integer-gauge/src/witness_index.py').read()
# reuse only the function definitions of implementation B (the module's main loop reads argv)
ns = {}
exec(src.split('for line in open(sys.argv[2]):')[0], ns)
flat_mpl, flat_json, valid, a = ns['flat_mpl'], ns['flat_json'], ns['valid'], ns['a']
from sympy import Integer
root = 'verified-table/ext/dronperminov_FastMatrixMultiplication/repo'
files = ['schemes/known/tensor/2x4x5_tensor.mpl', 'schemes/known/avivorly/2x8x8_m96_Q.json', 'schemes/results/Q/4x4x8_m95_Q.json']
for fn in files:
    path = os.path.join(root, fn)
    dims, U, V, W = flat_mpl(path) if fn.endswith('.mpl') else flat_json(path)
    r = len(U); ok = valid(dims, U, V, W)
    A = lambda s, t, u: a(dims, U, V, W, s, t, u)
    singles = [A(t, t, t) for t in range(r)]
    ns1 = sum(1 for v in singles if not v.is_integer)
    b2 = b3 = 0
    for s in range(r):
        for t in range(s + 1, r):
            if not (A(s, s, t) * A(t, t, s)).is_integer: b2 += 1
            if not (A(s, t, s) * A(t, s, t)).is_integer: b3 += 1
    print('B | %s | %s, %d products | valid: %s | single traces non-integer %d of %d; values %s | a(s,s,t)a(t,t,s) non-integer %d of %d | a(s,t,s)a(t,s,t) non-integer %d of %d' % (fn, 'x'.join(map(str, dims)), r, ok, ns1, r, sorted(set(str(v) for v in singles)), b2, r*(r-1)//2, b3, r*(r-1)//2), flush=True)
