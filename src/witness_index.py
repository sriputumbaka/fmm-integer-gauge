"""Implementation B.  Independent of witness_matrix.py: own parsers, sympy Rationals, and
a(s,t,u) = sum_{i,j,k} U_s[i,j] V_t[j,k] W_u[k,i] as a plain index sum on the flat coefficient lists.
Scheme validity is checked equation by equation (all (nmp)^2 Brent equations).
Usage: witness_index.py COLLECTION_ROOT witnesses.txt"""
import json, os, re, sys
from sympy import Rational, Integer

def flat_mpl(fn):
    s = open(fn).read(); s = s[s.index('TriadSet'):]; out = ([], [], []); dims = None
    for tri in s.split('Triad([')[1:]:
        ms = re.findall(r'Matrix\((\d+),\s*(\d+),\s*\[(\[.*?\])\]\)', tri, flags=re.S)
        for q, (a, b, body) in enumerate(ms): out[q].append([Rational(x) for x in re.findall(r'-?\d+(?:/\d+)?', body)])
        dims = (int(ms[0][0]), int(ms[0][1]), int(ms[1][1]))
    return (dims,) + out

def valid(dims, U, V, W):
    n, m, p = dims; r = len(U)
    sup = [[(y, V[t][y]) for y in range(m * p) if V[t][y] != 0] for t in range(r)]
    for x in range(n * m):
        acc = {}
        for t in range(r):
            ux = U[t][x]
            if ux == 0: continue
            for y, vy in sup[t]:
                row = acc.setdefault(y, [Integer(0)] * (p * n)); c = ux * vy
                for z in range(p * n):
                    if W[t][z] != 0: row[z] += c * W[t][z]
        i, j = divmod(x, m)
        for y in range(m * p):
            j2, k = divmod(y, p); row = acc.get(y, [Integer(0)] * (p * n))
            for z in range(p * n):
                k2, i2 = divmod(z, n)
                if row[z] != (1 if (j == j2 and k == k2 and i == i2) else 0): return False
    return True

def flat_json(fn):
    d = json.load(open(fn)); dims = tuple(d['n']); n, m, p = dims
    R = lambda M: [[Rational(str(x)) for x in r] for r in M]
    U, V, W = R(d['u']), R(d['v']), R(d['w'])
    if not valid(dims, U, V, W):   # other layout of w: row-major n x p
        W = [[row[i * p + k] for k in range(p) for i in range(n)] for row in W]
    return dims, U, V, W

def a(dims, U, V, W, s, t, u):
    n, m, p = dims; tot = Integer(0)
    for i in range(n):
        for j in range(m):
            x = U[s][i * m + j]
            if x == 0: continue
            for k in range(p): tot += x * V[t][j * p + k] * W[u][k * n + i]
    return tot

for line in open(sys.argv[2]):
    line = line.strip()
    if not line or line.startswith('#'): continue
    label, fn, S, sg, tau = [x.strip() for x in line.split('|')]
    S, sg, tau = ([int(x) for x in y.split()] for y in (S, sg, tau))
    assert sorted(S) == sorted(sg) == sorted(tau) and len(set(S)) == len(S)
    path = os.path.join(sys.argv[1], fn); dims, U, V, W = flat_mpl(path) if fn.endswith('.mpl') else flat_json(path)
    ok = valid(dims, U, V, W); val = Integer(1)
    for s, t, u in zip(S, sg, tau): val *= a(dims, U, V, W, s, t, u)
    print('%s | %dx%dx%d, %d products | valid: %s | S=%s sigma=%s tau=%s | value %s | %s' % (label, dims[0], dims[1], dims[2], len(U), 'yes' if ok else 'NO', S, sg, tau, val, 'NOT an integer' if val.q != 1 else 'integer'))
fn = [l for l in open(sys.argv[2]) if l.strip() and not l.startswith('#')][0].split('|')[1].strip()
dims, U, V, W = flat_mpl(os.path.join(sys.argv[1], fn)); i = next(i for i, x in enumerate(U[0]) if x != 0); U[0][i] += 1
print('self-test (one coefficient changed in memory) | valid: %s' % ('yes' if valid(dims, U, V, W) else 'NO'))
