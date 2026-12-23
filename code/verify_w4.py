"""Exact re-check of a bbw4.py run (second proof of g(4) >= 1, window-RLT relaxation).  Rebuilds all rows of bbw.py
(n=4, T=1) in Fractions, replays the tree, checks LP leaves: weak-duality bound of 'sum of slacks' > 0 (so no U with
all widths <= 1 in the box), and ball leaves against the full orbit of W0 (radius 0.08, local lemma local4.py).
Usage: python3 verify_w4.py bbw4.pkl
"""
import sys, pickle, itertools
from fractions import Fraction as Fr
from mpmath import iv
iv.dps = 50
n = 4; N = 5; T = Fr(1); NU = n*N
def vid(j,i): return j*N+i
k = NU; MV = {}
for j in range(n): MV[j] = k; k += 1
PR = {}
for j in range(n):
    for i in range(N):
        for l in range(i, N): PR[(vid(j,i),vid(j,l))] = k; k += 1
for i in range(N):
    for j in range(n):
        for jj in range(j+1, n): PR[(vid(j,i),vid(jj,i))] = k; k += 1
YV = {}
for j in range(n):
    for i in range(N): YV[(j,i)] = k; k += 1
MU = {}
for j in range(n): MU[j] = k; k += 1
def pr(a,b): return PR[(min(a,b),max(a,b))]
def acc(*pairs):
    d = {}
    for v,c in pairs: d[v] = d.get(v,0) + c
    return d
EQ = []
for j in range(n): EQ.append(({vid(j,i):1 for i in range(N)}, Fr(0)))
for j in range(n): EQ.append(({pr(vid(j,i),vid(j,i)):1 for i in range(N)}, Fr(1)))
for i in range(N): EQ.append(({pr(vid(j,i),vid(j,i)):1 for j in range(n)}, Fr(n,N)))
for i in range(N):
    for l in range(i+1, N): EQ.append(({pr(vid(j,i),vid(j,l)):1 for j in range(n)}, Fr(-1,N)))
for j in range(n):
    for kk in range(j+1, n): EQ.append(({pr(vid(j,i),vid(kk,i)):1 for i in range(N)}, Fr(0)))
for j in range(n):
    for l in range(N): EQ.append((acc(*[(pr(vid(j,i),vid(j,l)),1) for i in range(N)]), Fr(0)))
for j in range(n): EQ.append(({YV[(j,i)]:1 for i in range(N)}, Fr(0)))
S0 = k; SC = S0 + len(EQ); NV = SC + 1
ST = []
for j in range(n):
    for i in range(N):
        ST.append(({MV[j]:1, vid(j,i):-1, SC:-1}, Fr(0))); ST.append(({vid(j,i):1, MV[j]:-1, SC:-1}, T))
for j in range(n):
    for i in range(N):
        if (j,i) != (0,0): ST.append(({vid(j,i):1, 0:-1, SC:-1}, Fr(0))); ST.append(({vid(j,i):-1, 0:-1, SC:-1}, Fr(0)))
for j in range(1,n-1): ST.append(({vid(j+1,0):1, vid(j,0):-1, SC:-1}, Fr(0)))
for i in range(1,N-1): ST.append(({vid(0,i+1):1, vid(0,i):-1, SC:-1}, Fr(0)))
for r,(d,rhs) in enumerate(EQ):
    ST.append(({**d, S0+r:-1}, rhs)); ST.append(({**{v:-x for v,x in d.items()}, S0+r:-1}, -rhs))
for j in range(n):
    m = MV[j]; mu = MU[j]
    for i in range(N):
        for l in range(i, N):
            a, b = vid(j,i), vid(j,l); p = pr(a,b); yi, yl = YV[(j,i)], YV[(j,l)]
            ST.append((acc((p,-1),(yi,1),(yl,1),(mu,-1),(SC,-1)), Fr(0)))                       # (U_i-m)(U_l-m) >= 0
            ST.append((acc((mu,-1),(m,-2*T),(yi,1),(yl,1),(a,T),(b,T),(p,-1),(SC,-1)), T*T))      # (m+T-U_i)(m+T-U_l) >= 0
            for (aa, bb, ya, yb) in ((a,b,yi,yl),(b,a,yl,yi)):
                ST.append((acc((ya,-1),(yb,-1),(p,1),(mu,1),(m,T),(aa,-T),(SC,-1)), Fr(0)))       # (U_aa-m)(m+T-U_bb) >= 0
                if a == b: break
def mc(lo, hi):
    rows = []
    def bil(w, a, b):
        la, ua, lb, ub = lo[a], hi[a], lo[b], hi[b]
        rows.append(({w:-1, b:la, a:lb}, la*lb)); rows.append(({w:-1, b:ua, a:ub}, ua*ub))
        rows.append(({w:1, b:-ua, a:-lb}, -ua*lb)); rows.append(({w:1, b:-la, a:-ub}, -la*ub))
    def sq(w, a):
        la, ua = lo[a], hi[a]
        rows.append(({w:1, a:-(la+ua)}, -la*ua))
        for p in (la, ua, (la+ua)/2): rows.append(({w:-1, a:2*p}, p*p))
    for (a,b), w in PR.items():
        if a == b: sq(w, a)
        else: bil(w, a, b)
    for (j,i), w in YV.items(): bil(w, vid(j,i), MV[j])
    for j, w in MU.items(): sq(w, MV[j])
    return rows
def bounds(lo, hi):
    L = [Fr(-10)]*NV; U = [Fr(10)]*NV
    for v in range(NU+n): L[v], U[v] = lo[v], hi[v]
    for v in range(S0, NV): L[v], U[v] = Fr(0), Fr(100)
    return L, U
SCALE = 2**44
def lp_bound(lo, hi, y):
    rows = ST + mc(lo, hi); assert len(rows) == len(y)
    r = [Fr(0)]*NV
    for v in range(S0, NV): r[v] += 1
    const = Fr(0)
    for (d, rhs), yy in zip(rows, y):
        q = Fr(int(round(float(yy)*SCALE)), SCALE) if yy > 0 else Fr(0)
        if q == 0: continue
        for v, x in d.items(): r[v] += q*x
        const -= q*rhs
    L, U = bounds(lo, hi)
    return const + sum(min(r[v]*L[v], r[v]*U[v]) for v in range(NV))
s5 = iv.sqrt(iv.mpf(5)); cI = 1/s5; aI = (5+s5)/20
W0I = [[cI] + [(1 if kk==j else 0) - aI for kk in range(4)] for j in range(4)]
ORB = [[[sg[j]*W0I[rp[j]][cp[i]] for i in range(5)] for j in range(4)]
       for cp in itertools.permutations(range(5)) for rp in itertools.permutations(range(4)) for sg in itertools.product([1,-1], repeat=4)]
def fr2iv(f): return iv.mpf(f.numerator)/iv.mpf(f.denominator)
def in_ball(lo, hi, R):
    Ri = fr2iv(R)
    for Y in ORB:
        if all((fr2iv(lo[vid(j,i)]) - (Y[j][i]-Ri)).a >= 0 and ((Y[j][i]+Ri) - fr2iv(hi[vid(j,i)])).a >= 0 for j in range(4) for i in range(5)):
            return True
    return False
def main():
    D = pickle.load(open(sys.argv[1],'rb')); R = Fr(D['R']).limit_denominator(10**6); assert R <= Fr(2,25)
    M = T*n/N
    lo = [-M]*(NU+n); hi = [M]*(NU+n); lo[0] = Fr(28,64)          # 28/64 = 7/16 <= 1/sqrt5
    for j in range(1,n): lo[vid(j,0)] = Fr(0)
    for j in range(n): lo[NU+j] = -M; hi[NU+j] = Fr(0)
    stack = [(lo,hi)]; it = iter(D['events']); tot = dict(S=0, L=0, B=0); fails = 0; mn = None
    while stack:
        l, h = stack.pop(); e = next(it)
        if e[0] == 'S':
            q = e[1]; assert 0 <= q < NU; mid = (l[q]+h[q])/2; h1 = list(h); h1[q] = mid; l2 = list(l); l2[q] = mid
            stack += [(l2,h),(l,h1)]; tot['S'] += 1
        elif e[0] == 'L':
            b = lp_bound(l, h, e[1]); tot['L'] += 1
            if not b > 0: fails += 1; print("FAIL L", float(b))
            mn = b if mn is None or b < mn else mn
        else:
            tot['B'] += 1
            if not in_ball(l, h, R): fails += 1; print("FAIL B")
    assert next(it, None) is None
    print("TOTAL", tot, "fails", fails, "min LP bound (must be > 0):", float(mn))
    print("PASS" if fails == 0 else "FAIL")
main()
