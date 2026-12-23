"""Independent exact re-check of a bb4.py run (n=4).  Uses only Fractions / integers and mpmath intervals
(for the irrational ball centres).  Rebuilds every LP row from the (dyadic) box exactly, in the same order as
bb4.py, and evaluates the weak-duality bound  min_box (c + A^T y)^T x - y^T b  with y = rounded stored duals.
Checks: LP leaves bound > 1 (strict); ball leaves: box inside the max-norm ball of radius RLOC around some image
of W0 (orbit computed here, exact codes); X leaves: canonical inequalities contradict the box.
Usage: python3 verify4.py run.pkl [run2.pkl ...]
"""
import sys, pickle, itertools
from fractions import Fraction as Fr
from mpmath import iv
iv.dps = 50
NR, NC = 4, 5
def vid(j,i): return j*NC+i
T = 20
# ---- variable layout (re-derived) ----
PRODS = {}; k = 21
for j in range(NR):
    for i in range(NC):
        for l in range(i, NC): PRODS[(vid(j,i), vid(j,l))] = k; k += 1
for i in range(NC):
    for j in range(NR):
        for jj in range(j+1, NR): PRODS[(vid(j,i), vid(jj,i))] = k; k += 1
NPE = k
EQ = []
for j in range(NR): EQ.append(({vid(j,i):1 for i in range(NC)}, Fr(0)))
for j in range(NR): EQ.append(({PRODS[(vid(j,i),vid(j,i))]:1 for i in range(NC)}, Fr(1)))
for i in range(NC): EQ.append(({PRODS[(vid(j,i),vid(j,i))]:1 for j in range(NR)}, Fr(4,5)))
for i in range(NC):
    for l in range(i+1, NC): EQ.append(({PRODS[(vid(j,i),vid(j,l))]:1 for j in range(NR)}, Fr(-1,5)))
for j in range(NR):
    for kk in range(j+1, NR): EQ.append(({PRODS[(vid(j,i),vid(kk,i))]:1 for i in range(NC)}, Fr(0)))
for j in range(NR):
    for l in range(NC):
        d = {}
        for i in range(NC):
            a,b = sorted((vid(j,i), vid(j,l))); d[PRODS[(a,b)]] = d.get(PRODS[(a,b)],0) + 1
        EQ.append((d, Fr(0)))
S0 = NPE; SC = S0 + len(EQ); NV = SC + 1
STATIC = []
for j in range(NR):
    for i in range(NC):
        for kk in range(NC):
            if i != kk: STATIC.append(({vid(j,i):1, vid(j,kk):-1, T:-1}, Fr(0)))
for j in range(NR):
    for i in range(NC):
        if (j,i) != (0,0):
            STATIC.append(({vid(j,i):1, 0:-1, SC:-1}, Fr(0))); STATIC.append(({vid(j,i):-1, 0:-1, SC:-1}, Fr(0)))
STATIC.append(({vid(2,0):1, vid(1,0):-1, SC:-1}, Fr(0))); STATIC.append(({vid(3,0):1, vid(2,0):-1, SC:-1}, Fr(0)))
for i in range(1,4): STATIC.append(({vid(0,i+1):1, vid(0,i):-1, SC:-1}, Fr(0)))
for r,(d,rhs) in enumerate(EQ):
    s = S0 + r
    STATIC.append(({**d, s:-1}, rhs)); STATIC.append(({**{v:-x for v,x in d.items()}, s:-1}, -rhs))
def mc(lo, hi):
    rows = []
    for (a,b), w in PRODS.items():
        la, ua, lb, ub = lo[a], hi[a], lo[b], hi[b]
        if a == b:
            rows.append(({w:1, a:-(la+ua)}, -la*ua))
            for p in (la, ua, (la+ua)/2): rows.append(({w:-1, a:2*p}, p*p))
        else:
            rows.append(({w:-1, b:la, a:lb}, la*lb)); rows.append(({w:-1, b:ua, a:ub}, ua*ub))
            rows.append(({w:1, b:-ua, a:-lb}, -ua*lb)); rows.append(({w:1, b:-la, a:-ub}, -la*ub))
    return rows
def bounds(lo, hi):
    L = [Fr(0)]*NV; U = [Fr(0)]*NV
    for v in range(20): L[v], U[v] = lo[v], hi[v]
    L[T], U[T] = Fr(0), Fr(2)
    for (a,b), w in PRODS.items():
        if a == b:
            sq = [lo[a]**2, hi[a]**2]; L[w] = Fr(0) if lo[a] <= 0 <= hi[a] else min(sq); U[w] = max(sq)
        else:
            c = [lo[a]*lo[b], lo[a]*hi[b], hi[a]*lo[b], hi[a]*hi[b]]; L[w], U[w] = min(c), max(c)
    for v in range(S0, NV): L[v], U[v] = Fr(0), Fr(100)
    return L, U
SCALE = 2**44
def lp_bound(lo, hi, y):
    rows = STATIC + mc(lo, hi)
    assert len(rows) == len(y), (len(rows), len(y))
    r = [Fr(0)]*NV; r[T] += 1
    for v in range(S0, NV): r[v] += 10
    const = Fr(0)
    for (d, rhs), yy in zip(rows, y):
        if yy <= 0: continue
        q = Fr(int(round(float(yy)*SCALE)), SCALE)
        if q == 0: continue
        for v, x in d.items(): r[v] += q*x
        const -= q*rhs
    L, U = bounds(lo, hi)
    return const + sum(min(r[v]*L[v], r[v]*U[v]) for v in range(NV))
def lin_infeasible(lo, hi):
    if any(lo[vid(j,i)] > hi[0] or -hi[vid(j,i)] > hi[0] for j in range(NR) for i in range(NC) if (j,i)!=(0,0)): return True
    if lo[vid(2,0)] > hi[vid(1,0)] or lo[vid(3,0)] > hi[vid(2,0)]: return True
    if any(lo[vid(0,i+1)] > hi[vid(0,i)] for i in range(1,4)): return True
    return False
# ---- exact orbit of W0 ----
s5 = iv.sqrt(iv.mpf(5)); cI = 1/s5; aI = (5+s5)/20
W0I = [[cI] + [(1 if kk==j else 0) - aI for kk in range(4)] for j in range(4)]
ORB = []
for cp in itertools.permutations(range(5)):
    for rp in itertools.permutations(range(4)):
        for sg in itertools.product([1,-1], repeat=4):
            ORB.append([[sg[j]*W0I[rp[j]][cp[i]] for i in range(5)] for j in range(4)])
def fr2iv(f): return iv.mpf(f.numerator)/iv.mpf(f.denominator)
def in_ball(lo, hi, R):
    Ri = fr2iv(R)
    for Y in ORB:
        ok = True
        for j in range(4):
            for i in range(5):
                v = vid(j,i); y = Y[j][i]
                if not (fr2iv(lo[v]) - (y - Ri)).a >= 0 or not ((y + Ri) - fr2iv(hi[v])).a >= 0: ok = False; break
            if not ok: break
        if ok: return True
    return False
def root_box():
    lo = [Fr(-4,5)]*20; hi = [Fr(4,5)]*20; lo[0] = Fr(7,16)
    for j in range(1,4): lo[vid(j,0)] = Fr(0)
    return lo, hi
def main():
    tot = dict(L=0, B=0, X=0, S=0); minmargin = None; fails = 0; seen_roots = set(); depth0 = None
    for fn in sys.argv[1:]:
        D = pickle.load(open(fn, 'rb'))
        R = Fr(D['RLOC']).limit_denominator(10**6); assert float(R) <= 0.08 + 1e-12
        depth = D['depth']; depth0 = depth if depth0 is None else depth0; assert depth == depth0
        lo, hi = root_box(); roots = [(lo, hi)]
        for _ in range(depth):
            new = []
            for (l,h) in roots:
                q = max(range(20), key=lambda v: (h[v]-l[v], -v)); mid = (l[q]+h[q])/2
                h1 = list(h); h1[q] = mid; l2 = list(l); l2[q] = mid; new += [(l,h1), (list(l2),h)]
            roots = new
        for kroot, ev in D['events'].items():
            seen_roots.add(kroot); stack = [roots[kroot]]; it = iter(ev)
            while stack:
                l, h = stack.pop(); e = next(it)
                if e[0] == 'S':
                    q = e[1]; mid = (l[q]+h[q])/2
                    h1 = list(h); h1[q] = mid; l2 = list(l); l2[q] = mid
                    stack += [(l2, h), (l, h1)]; tot['S'] += 1
                elif e[0] == 'L':
                    b = lp_bound(l, h, e[1]); tot['L'] += 1
                    if not b > 1: fails += 1; print("FAIL L", float(b))
                    m = b - 1; minmargin = m if minmargin is None or m < minmargin else minmargin
                    if tot['L'] % 5000 == 0: print(tot, "min margin", float(minmargin), flush=True)
                elif e[0] == 'B':
                    tot['B'] += 1
                    if not in_ball(l, h, R): fails += 1; print("FAIL B")
                elif e[0] == 'X':
                    tot['X'] += 1
                    if not lin_infeasible(l, h): fails += 1; print("FAIL X")
            assert next(it, None) is None, "extra events"
        nroots = 2**depth
    assert seen_roots == set(range(nroots)), "not all roots covered"
    print("TOTAL", tot, "fails", fails, "min LP margin", float(minmargin) if minmargin is not None else None)
    print("PASS" if fails == 0 else "FAIL")
if __name__ == "__main__":
    main()
