"""Rigorous lower bound for the largest regular n-simplex in the unit n-cube from a numerical U (n x (n+1)).
Construction: B = Helmert orthonormal basis of 1^perp in R^{n+1} (exact entries, evaluated in mpmath intervals);
V0 = U B (n x n, nearly orthogonal); S = rational skew matrix with V0 ~ (I-S)(I+S)^{-1}; V = (I-S)(I+S)^{-1} is
EXACTLY orthogonal (rational, Fractions).  U' = V B^T has orthonormal rows and zero row sums exactly; its row ranges
are evaluated in interval arithmetic.  Then the points s*(columns of U') + shift form a regular simplex of edge s in
the cube for s = sqrt2 / max range (all rigorous; we output a certified lower bound on s).
Usage: python3 lower_bound.py file.npy
"""
import sys, numpy as np
from fractions import Fraction as Fr
from mpmath import iv, mp
iv.dps = 40
U = np.load(sys.argv[1]); n = U.shape[0]; N = n+1
# Helmert basis columns b_k (k=1..n): (1,...,1,-k,0..)/sqrt(k(k+1))
def helmert_iv():
    B = [[iv.mpf(0)]*n for _ in range(N)]
    for k in range(1, N):
        nrm = iv.sqrt(iv.mpf(k*(k+1)))
        for i in range(k): B[i][k-1] = 1/nrm
        B[k][k-1] = iv.mpf(-k)/nrm
    return B
Bf = np.zeros((N, n))
for k in range(1, N):
    Bf[:k, k-1] = 1/np.sqrt(k*(k+1)); Bf[k, k-1] = -k/np.sqrt(k*(k+1))
V0 = U @ Bf
# exact rational orthogonal V close to V0: product of Householder reflections with rational vectors, times signs
def matmul(A, B): return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def householder_exact(V0):
    A = V0.copy(); vs = []
    for k in range(n):
        x = A[k:, k].copy(); e = np.zeros_like(x); e[0] = np.linalg.norm(x) * (-1 if x[0] > 0 else 1)
        v = np.zeros(n); v[k:] = x - e
        if np.linalg.norm(v) < 1e-14: vs.append(None); continue
        H = np.eye(n) - 2*np.outer(v, v)/(v@v); A = H @ A; vs.append(v)
    dsg = np.sign(np.diag(A))           # A ~ diag(+-1)
    # V0 = H_0 H_1 ... H_{n-1} A  (each H symmetric involution)
    Dn = 2**40
    M = [[Fr(int(i==j)) for j in range(n)] for i in range(n)]
    for v in vs:
        if v is None: continue
        vr = [Fr(int(round(t*Dn)), Dn) for t in v]; vv = sum(t*t for t in vr)
        H = [[Fr(int(i==j)) - 2*vr[i]*vr[j]/vv for j in range(n)] for i in range(n)]
        M = matmul(M, H)
    return [[M[i][j]*int(dsg[j]) for j in range(n)] for i in range(n)]
V = householder_exact(V0)
VVt = matmul(V, [list(r) for r in zip(*V)])
assert all(VVt[i][j] == (1 if i==j else 0) for i in range(n) for j in range(n)), "V not orthogonal"
def fr2iv(f): return iv.mpf(f.numerator)/iv.mpf(f.denominator)
B = helmert_iv()
Up = [[sum(fr2iv(V[j][k]) * B[i][k] for k in range(n)) for i in range(N)] for j in range(n)]
Wup = iv.mpf(0)
for j in range(n):
    # range upper bound: max_i hi - min_i lo
    mx = max(x.b for x in Up[j]); mn = min(x.a for x in Up[j])
    Wup = max(Wup, iv.mpf(mx) - iv.mpf(mn))
Wb = iv.mpf(Wup.b)
s_lo = (iv.sqrt(iv.mpf(2)) / Wb).a
print("n=%d  numerical W=%.15f s=%.15f" % (n, (U.max(1)-U.min(1)).max(), np.sqrt(2)/(U.max(1)-U.min(1)).max()))
print("certified: max row range <= %s ; edge s >= %s" % (mp.nstr(Wb.b, 17), mp.nstr(s_lo, 17)))
