# Try to express every entry of the refined n=6 optimum in Q(W) (W = optimal width, degree 8) and verify exactly.
import sys, numpy as np, mpmath as mp, sympy as sp
sys.argv = ['refine', '/home/user/sic/best2_6_s1.npy']
src = open('/mnt/project-files/open-problems/simplex-in-cube/code/refine.py').read().split('W = x[-1]; s =')[0].replace('mp.mp.dps = 60','mp.mp.dps = 160').replace('**-55','**-150').replace('range(30)','range(40)')
g = {}; exec(src, g)
x = g['x']; n, N = 6, 7; mp.mp.dps = 160
W = x[-1]
basis = [W**k for k in range(8)]
w = sp.symbols('w'); fW = sp.Poly(10784*w**8 - 10336*w**6 + 1496*w**4 - 72*w**2 + 1, w)
print("W^2 quartic irreducible:", sp.Poly(10784*w**4 - 10336*w**3 + 1496*w**2 - 72*w + 1, w).is_irreducible, " fW irreducible:", fW.is_irreducible)
E = []
for j in range(n):
    row = []
    for i in range(N):
        v = x[j*N+i]
        rel = mp.pslq([v] + basis, maxcoeff=10**12, maxsteps=10**6)
        if rel is None or rel[0] == 0: print("no relation for entry", j, i, mp.nstr(v, 20)); sys.exit()
        row.append(-sum(sp.Rational(rel[k+1]) * w**k for k in range(8)) / rel[0])
    E.append(row)
red = lambda e: sp.rem(sp.Poly(sp.expand(e), w), fW)
ok = all(red(sum(E[j][i]*E[k][i] for i in range(N)) - (1 if j==k else 0)).is_zero for j in range(n) for k in range(j, n))
ok2 = all(red(sum(E[j])).is_zero for j in range(n))
print("exact UU^T = I mod f_W:", ok, "  zero row sums:", ok2)
# widths: each row max - min must equal w exactly (identify argmax/argmin numerically, then check exactly)
Wn = float(W); allw = True
for j in range(n):
    vals = [float(x[j*N+i]) for i in range(N)]; a = int(np.argmax(vals)); b = int(np.argmin(vals))
    allw &= red(E[j][a] - E[j][b] - w).is_zero
print("every row width equals W exactly:", allw, "; W =", mp.nstr(W, 30), " s = sqrt2/W =", mp.nstr(mp.sqrt(2)/W, 30))
print("max coefficient denominators:", max(sp.fraction(sp.together(e))[1] for r in E for e in r))
