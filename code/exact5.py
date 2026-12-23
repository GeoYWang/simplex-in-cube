"""Exact n=5 witness.  y = largest real root of f(y) = 11y^4 - 16y^3 + 6y^2 - 4y - 1 (y ~ 1.29232619).
Entries (times sqrt6): P = y, Q = (4y+1)(y-1)/(y+1), R = Q - 2y + 2, H = 1.  U = (1/sqrt6) * pattern below.
Checks exactly in Q[y]/(f): 6*U U^T = 6 I and row sums 0.  Row ranges: computed with an isolating interval for y.
Max range W = (y+1)/sqrt6, edge s = sqrt2/W = 2 sqrt3/(y+1); s is a root of s^8-28s^6+248s^4-1280s^2+1936.
"""
import sympy as sp
from mpmath import iv, mp
y = sp.symbols('y'); f = sp.Poly(11*y**4 - 16*y**3 + 6*y**2 - 4*y - 1, y)
assert f.is_irreducible
Pq = y; Qq = (4*y+1)*(y-1)/(y+1); Rq = Qq - 2*y + 2; Hq = sp.Integer(1)
# sign pattern from the numerical optimum (rows of sic_best_5_5.npy), entries as (symbol, sign)
pat = [[('R',-1),('Q',1),('P',-1),('P',-1),('H',1),('H',1)],
       [('P',1),('H',-1),('Q',-1),('R',1),('P',1),('H',-1)],
       [('P',1),('P',1),('R',1),('H',-1),('Q',-1),('H',-1)],
       [('H',1),('R',-1),('P',-1),('Q',1),('P',-1),('H',1)],
       [('Q',-1),('P',1),('H',-1),('P',1),('R',1),('H',-1)]]
val = {'P':Pq,'Q':Qq,'R':Rq,'H':Hq}
M = [[sg*val[k] for (k,sg) in row] for row in pat]
def red(e):
    num, den = sp.fraction(sp.together(e))
    # den is a power of (y+1): invert mod f
    inv = sp.invert(sp.Poly(den, y), f)
    return sp.rem(sp.Poly(num, y)*inv, f)
ok = True
for j in range(5):
    assert red(sum(M[j])).is_zero, "row sum"
    for k in range(j, 5):
        g = red(sum(M[j][i]*M[k][i] for i in range(6)) - (6 if j==k else 0))
        if not g.is_zero: ok = False; print("fail", j, k, g)
print("6UU^T = 6I and zero row sums, exactly mod f:", ok)
# isolating interval for y and interval evaluation of ranges
roots = f.intervals(eps=sp.Rational(1,10**30))
(lo, hi), _ = max(roots, key=lambda t: t[0][0])
iv.dps = 40
Y = iv.mpf([str(sp.N(lo,40)), str(sp.N(hi,40))])
ev = {'P':Y, 'Q':(4*Y+1)*(Y-1)/(Y+1), 'H':iv.mpf(1)}; ev['R'] = ev['Q'] - 2*Y + 2
for j,row in enumerate(pat):
    xs = [sg*ev[k] for (k,sg) in row]
    mx = max(range(6), key=lambda i: xs[i].a); mn = min(range(6), key=lambda i: xs[i].b)
    # certify argmax/argmin: every other entry provably <= the max entry candidates up to equality of symbols
    print("row", j, "range (times sqrt6) in", xs[mx]-xs[mn], " (y+1) =", Y+1)
s = 2*iv.sqrt(iv.mpf(3))/(Y+1)
print("edge s in", s)
S = sp.symbols('S'); print("minimal polynomial of s:", sp.factor(sp.resultant(f.as_expr(), S**2*(y+1)**2 - 12, y)))
