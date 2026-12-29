"""Implementation A.  Exact rational arithmetic with fractions.Fraction.
a(s,t,u) is computed as the trace of the matrix product U_s V_t W_u.
Scheme validity is checked by accumulating the full tensor sum_t U_t (x) V_t (x) W_t and subtracting the
matrix multiplication tensor.
Usage: witness_matrix.py COLLECTION_ROOT witnesses.txt"""
import json, os, re, sys
from fractions import Fraction
from collections import defaultdict

def load_mpl(fn):
    s = open(fn).read(); s = s[s.index('TriadSet'):]
    U, V, W = [], [], []; dims = None
    for tri in s.split('Triad([')[1:]:
        ms = re.findall(r'Matrix\((\d+),\s*(\d+),\s*\[(\[.*?\])\]\)', tri, flags=re.S)
        assert len(ms) == 3
        rows = []
        for r_, c_, body in ms:
            vals = [Fraction(x) for x in re.findall(r'-?\d+(?:/\d+)?', body)]
            assert len(vals) == int(r_) * int(c_); rows.append(vals)
        dims = (int(ms[0][0]), int(ms[0][1]), int(ms[1][1]))
        U.append(rows[0]); V.append(rows[1]); W.append(rows[2])
    return dims, U, V, W

def residual(U, V, W, n, m, p):
    T = defaultdict(Fraction)
    for u, v, w in zip(U, V, W):
        un = [(x, a) for x, a in enumerate(u) if a]; vn = [(y, b) for y, b in enumerate(v) if b]; wn = [(z, c) for z, c in enumerate(w) if c]
        for x, a in un:
            for y, b in vn:
                ab = a * b
                for z, c in wn: T[(x, y, z)] += ab * c
    for i in range(n):
        for j in range(m):
            for k in range(p): T[(i * m + j, j * p + k, k * n + i)] -= 1
    return {k: v for k, v in T.items() if v}

def load_json(fn):
    d = json.load(open(fn)); n, m, p = d['n']
    F = lambda M: [[Fraction(str(x)) for x in row] for row in M]
    U, V, W = F(d['u']), F(d['v']), F(d['w'])
    # two layouts of w occur: index k*n+i (ours), or row-major n x p; pick the one that makes the scheme valid
    if residual(U, V, W, n, m, p):
        W2 = [[row[i * p + k] for k in range(p) for i in range(n)] for row in W]
        if not residual(U, V, W2, n, m, p): W = W2
    return (n, m, p), U, V, W

def mat(v, r, c): return [[v[i * c + j] for j in range(c)] for i in range(r)]
def mm(A, B): return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def tr(A): return sum(A[i][i] for i in range(len(A)))

def main(root, spec):
    for line in open(spec):
        line = line.strip()
        if not line or line.startswith('#'): continue
        label, fn, S, sg, tau = [x.strip() for x in line.split('|')]
        S, sg, tau = ([int(x) for x in y.split()] for y in (S, sg, tau))
        assert sorted(S) == sorted(sg) == sorted(tau) and len(set(S)) == len(S), 'sigma, tau must be permutations of S'
        path = os.path.join(root, fn); dims, U, V, W = load_mpl(path) if fn.endswith('.mpl') else load_json(path)
        n, m, p = dims; ok = not residual(U, V, W, n, m, p)
        Um = lambda t: mat(U[t], n, m); Vm = lambda t: mat(V[t], m, p); Wm = lambda t: mat(W[t], p, n)
        val = Fraction(1)
        for s, t, u in zip(S, sg, tau): val *= tr(mm(mm(Um(s), Vm(t)), Wm(u)))
        print('%s | %dx%dx%d, %d products | valid: %s | S=%s sigma=%s tau=%s | value %s | %s' % (label, n, m, p, len(U), 'yes' if ok else 'NO', S, sg, tau, val, 'NOT an integer' if val.denominator != 1 else 'integer'))

def control(root, fn):
    """All single traces a(t,t,t) and both kinds of pair invariant of an integer scheme must be integers."""
    dims, U, V, W = load_json(os.path.join(root, fn)); n, m, p = dims; r = len(U)
    assert all(x.denominator == 1 for M in (U, V, W) for row in M for x in row), 'control scheme is not integral'
    Um = [mat(u, n, m) for u in U]; Vm = [mat(v, m, p) for v in V]; Wm = [mat(w, p, n) for w in W]
    UV = [[mm(Um[s], Vm[t]) for t in range(r)] for s in range(r)]
    a = lambda s, t, u: tr(mm(UV[s][t], Wm[u]))
    bad1 = sum(a(t, t, t).denominator != 1 for t in range(r)); bad2 = bad3 = 0; npair = 0
    for s in range(r):
        for t in range(s + 1, r):
            npair += 1; bad2 += (a(s, s, t) * a(t, t, s)).denominator != 1; bad3 += (a(s, t, s) * a(t, s, t)).denominator != 1
    print('control %s | integer coefficients | non-integer single traces %d of %d | non-integer a(s,s,t)a(t,t,s) %d of %d | non-integer a(s,t,s)a(t,s,t) %d of %d' % (os.path.basename(fn), bad1, r, bad2, npair, bad3, npair))

def selftest(root, spec):
    """Negative control: one coefficient of the first scheme changed in memory must make it invalid."""
    fn = [l for l in open(spec) if l.strip() and not l.startswith('#')][0].split('|')[1].strip()
    dims, U, V, W = load_mpl(os.path.join(root, fn)); i = next(i for i, x in enumerate(U[0]) if x); U[0][i] += 1
    print('self-test (one coefficient changed in memory) | valid: %s' % ('yes' if not residual(U, V, W, *dims) else 'NO'))

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2]); selftest(sys.argv[1], sys.argv[2])
    if len(sys.argv) > 3: control(sys.argv[1], sys.argv[3])
