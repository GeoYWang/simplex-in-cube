# Exact witnesses: n=8 (edge 2, coordinates in {0,1/2,1}) and n=10 (edge 3/sqrt2, one vertex irrational).
import numpy as np, sympy as sp, itertools
def exact_from(fn, n):
    U = np.load(fn); W = (U.max(1)-U.min(1)).max(); s = np.sqrt(2)/W
    X = ((s/np.sqrt(2))*(U-U.min(1,keepdims=True))).T      # vertices as rows
    return X, s
X, s = exact_from('/home/user/sic/best2_8_s7.npy', 8)
V = [[sp.Rational(round(2*x), 2) for x in row] for row in X]
assert np.abs(np.array(V, dtype=float) - X).max() < 1e-9
d2 = {sum((a-b)**2 for a,b in zip(V[i],V[j])) for i,j in itertools.combinations(range(9),2)}
print("n=8 vertices:"); [print(' ', [str(x) for x in r]) for r in V]
print("n=8: all coordinates in [0,1]:", all(0 <= x <= 1 for r in V for x in r), " squared edges:", d2)
X, s = exact_from('/home/user/sic/best2_10_s7.npy', 10)
c = sp.symbols('c')
V = []
for row in X:
    if any(abs(x-0.1525) < 1e-3 for x in row):
        V.append([c if abs(x-0.1525) < 1e-3 else 1-c for x in row])
    else:
        V.append([sp.Rational(round(2*x), 2) for x in row])
        assert np.abs(np.array(V[-1], dtype=float) - row).max() < 1e-9
eqs = set()
for i,j in itertools.combinations(range(11),2):
    eqs.add(sp.expand(sum((a-b)**2 for a,b in zip(V[i],V[j])) - sp.Rational(9,2)))
eqs.discard(0)
print("n=10 distinct remaining equations:", eqs)
sols = [r for r in sp.solve(list(eqs)[0], c) if 0 <= float(r) <= 1 and abs(float(r)-0.1525) < 1e-3]
cv = sols[0]; print("c =", cv, float(cv))
print("n=10: all equations hold:", all(sp.simplify(e.subs(c, cv)) == 0 for e in eqs),
      " coordinates in [0,1]:", all(0 <= float(x.subs(c,cv) if hasattr(x,'subs') else x) <= 1 for r in V for x in r))
print("so s(10) >= 3/sqrt2 =", float(3/sp.sqrt(2)))
# n=12: coordinates in {0, 1/2, 1, c, 1-c}, edge sqrt6
X, s = exact_from('/home/user/sic/best2_12_s7.npy', 12)
cn = float(X[(X > 0.01) & (X < 0.2)].ravel()[0])
def sym(x):
    if abs(x - cn) < 1e-6: return c
    if abs(x - (1-cn)) < 1e-6: return 1 - c
    r = sp.Rational(round(2*x), 2); assert abs(float(r) - x) < 1e-6; return r
V = [[sym(x) for x in row] for row in X]
eqs = {sp.expand(sum((a-b)**2 for a,b in zip(V[i],V[j])) - 6) for i,j in itertools.combinations(range(13),2)}
eqs.discard(0)
print("n=12 distinct remaining equations:", eqs)
cand = set()
for e in eqs:
    for r in sp.solve(e, c):
        if abs(complex(r) - cn) < 1e-6: cand.add(sp.nsimplify(r))
cv = list(cand)[0]
print("c =", cv, float(cv), "| all equations hold:", all(sp.simplify(e.subs(c, cv)) == 0 for e in eqs),
      "| coordinates in [0,1]:", all(0 <= float(sp.sympify(x).subs(c, cv)) <= 1 for r in V for x in r))
print("so s(12) >= sqrt6 =", float(sp.sqrt(6)))
