"""Dimension of the solution variety's tangent space at a scheme (rank of the Brent Jacobian mod a prime),
compared with the dimension count n^2 + m^2 + p^2 - 2 + 2r of the trivial symmetries (GL x GL x GL sandwich
modulo its two-dimensional kernel, plus two free scalars per product).  Single implementation, one prime."""
import os, sys, numpy as np; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from witness_matrix import load_mpl
def rank_mod(M, q):
    M = M.copy() % q; r = 0; rows, cols = M.shape
    for c in range(cols):
        piv = np.nonzero(M[r:, c])[0]
        if len(piv) == 0: continue
        pr = r + piv[0]; M[[r, pr]] = M[[pr, r]]
        M[r] = (M[r] * pow(int(M[r, c]), -1, q)) % q
        nz = np.nonzero(M[:, c])[0]; nz = nz[nz != r]
        M[nz] = (M[nz] - np.outer(M[nz, c], M[r])) % q
        r += 1
        if r == rows: break
    return r
def tangent(dims, U, V, W, q=1000003):
    n, m, p = dims; r = len(U); na, nb, nc = n*m, m*p, p*n
    f = lambda x: (x.numerator * pow(x.denominator, -1, q)) % q
    U = np.array([[f(x) for x in u] for u in U], dtype=np.int64); V = np.array([[f(x) for x in v] for v in V], dtype=np.int64); W = np.array([[f(x) for x in w] for w in W], dtype=np.int64)
    J = np.zeros((na * nb * nc, r * (na + nb + nc)), dtype=np.int64); col = 0
    for t in range(r):
        vw = np.outer(V[t], W[t]) % q; uw = np.outer(U[t], W[t]) % q; uv = np.outer(U[t], V[t]) % q
        for x in range(na): T = np.zeros((na, nb, nc), dtype=np.int64); T[x] = vw; J[:, col] = T.ravel(); col += 1
        for y in range(nb): T = np.zeros((na, nb, nc), dtype=np.int64); T[:, y, :] = uw; J[:, col] = T.ravel(); col += 1
        for z in range(nc): T = np.zeros((na, nb, nc), dtype=np.int64); T[:, :, z] = uv; J[:, col] = T.ravel(); col += 1
    rk = rank_mod(J.T, q)  # rank via transpose (fewer rows)
    triv = n*n + m*m + p*p - 2 + 2 * r
    return J.shape[1] - rk, triv
if __name__ == '__main__':
    # Usage: tangent.py COLLECTION_ROOT
    P = os.path.join(sys.argv[1], 'schemes', 'known', 'tensor')
    for name in ['2x4x5', '3x3x6', '3x4x7']:
        dims, U, V, W = load_mpl(os.path.join(P, name + '_tensor.mpl')); k, triv = tangent(dims, U, V, W)
        print('%s, %d products: kernel of the Brent Jacobian mod 1000003 has dimension %d; trivial symmetries %d; difference %d' % (name, len(U), k, triv, k - triv), flush=True)
