import sys, os
sys.path.insert(0, 'public-repos/fmm-integer-gauge/src')
import witness_matrix as wm
root = 'verified-table/ext/dronperminov_FastMatrixMultiplication/repo'
files = ['schemes/known/tensor/2x4x5_tensor.mpl', 'schemes/known/avivorly/2x8x8_m96_Q.json', 'schemes/results/Q/4x4x8_m95_Q.json']
for fn in files:
    path = os.path.join(root, fn)
    dims, U, V, W = wm.load_mpl(path) if fn.endswith('.mpl') else wm.load_json(path)
    n, m, p = dims; r = len(U)
    ok = not wm.residual(U, V, W, n, m, p)
    Um = [wm.mat(u, n, m) for u in U]; Vm = [wm.mat(v, m, p) for v in V]; Wm = [wm.mat(w, p, n) for w in W]
    UV = [[wm.mm(Um[s], Vm[t]) for t in range(r)] for s in range(r)]
    a = lambda s, t, u: wm.tr(wm.mm(UV[s][t], Wm[u]))
    singles = [(t + 1, a(t, t, t)) for t in range(r)]
    nonint = [(t, v) for t, v in singles if v.denominator != 1]
    frac_coeffs = sum(x.denominator != 1 for M in (U, V, W) for row in M for x in row)
    bad2 = []; bad3 = []
    for s in range(r):
        for t in range(s + 1, r):
            v2 = a(s, s, t) * a(t, t, s); v3 = a(s, t, s) * a(t, s, t)
            if v2.denominator != 1: bad2.append((s + 1, t + 1, v2))
            if v3.denominator != 1: bad3.append((s + 1, t + 1, v3))
    print('%s | %dx%dx%d, %d products | valid: %s | fractional coefficients: %d' % (fn, n, m, p, r, ok, frac_coeffs))
    print('  single traces a(t,t,t): %d non-integer of %d; values: %s' % (len(nonint), r, sorted(set(str(v) for _, v in singles))))
    print('  non-integer singles (product, value): %s' % nonint[:20])
    print('  pair a(s,s,t)a(t,t,s): %d non-integer of %d; first: %s' % (len(bad2), r*(r-1)//2, bad2[:5]))
    print('  pair a(s,t,s)a(t,s,t): %d non-integer of %d; first: %s' % (len(bad3), r*(r-1)//2, bad3[:5]))
