"""[bbn.py: generalisation of bb4.py to any n, with a target T below the optimum and no local balls.
 Proves W(U) >= T, i.e. edge <= sqrt2/T.  Env N_DIM=n, TARGET=T (decimal string).]
Branch and bound, n=4: prove W(U) >= 1 for every 4x5 U with orthonormal rows and zero row sums,
in canonical form (U11 = max|U|, U21>=U31>=U41>=0, U12>=U13>=U14>=U15), outside the local balls
(max-norm radius RLOC around the canonical images of W0; inside them local4.py gives W >= 1).
Domain restriction under the hypothesis W<1: U11 in [7/16, 4/5], all |U_ji| <= 4/5.
LP relaxation (elastic): vars U(20), t, products, slacks. Objective t + MPEN*sum(slacks). Every true U in box
gives a feasible LP point with slacks 0 and value W(U), so LP value >= 1 excludes the box.
Usage: python3 bb4.py RLOC outfile [root_split_depth worker nworkers]
Event log (DFS order): per popped node one of  ('S',q) split coord q;  ('L',y) LP leaf with dual y;
('B',k) inside ball k;  ('X',) canonical-linear infeasible.
"""
import sys, time, json, pickle
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
sys.path.insert(0, __file__.rsplit('/',1)[0])
import os
from fractions import Fraction as _F
NR = int(os.environ.get('N_DIM','4')); NC = NR+1
TARGET = _F(os.environ.get('TARGET','1'))
NU = NR*NC
MPEN = 10.0
def vid(j,i): return j*NC+i
T = NU
def make_index():
    prods = {}  # key (a,b) a<=b var indices of U -> var index
    k = NU+1
    for j in range(NR):
        for i in range(NC):
            for l in range(i, NC):
                prods[(vid(j,i), vid(j,l))] = k; k += 1
    for i in range(NC):
        for j in range(NR):
            for jj in range(j+1, NR):
                prods[(vid(j,i), vid(jj,i))] = k; k += 1
    return prods, k
PRODS, NP_END = make_index()
# equality rows (as dict coef, rhs) -- each gets a slack s_r >= 0 with |row - rhs| <= s_r
def eq_rows():
    rows = []
    for j in range(NR): rows.append(({vid(j,i):1 for i in range(NC)}, 0))
    for j in range(NR): rows.append(({PRODS[(vid(j,i),vid(j,i))]:1 for i in range(NC)}, 1))
    for i in range(NC): rows.append(({PRODS[(vid(j,i),vid(j,i))]:1 for j in range(NR)}, NR))  # rhs/NC
    for i in range(NC):
        for l in range(i+1, NC):
            rows.append(({PRODS[(vid(j,i),vid(j,l))]:1 for j in range(NR)}, -1))       # rhs/5
    for i in range(NC):
        pass
    # row orthogonality: sum_i U_ji U_ki = 0
    for j in range(NR):
        for k in range(j+1, NR):
            rows.append(({PRODS[(vid(j,i),vid(k,i))]:1 for i in range(NC)}, 0))
    # RLT: U_jl * (sum_i U_ji) = 0
    for j in range(NR):
        for l in range(NC):
            d = {}
            for i in range(NC):
                a,b = sorted((vid(j,i), vid(j,l)))
                d[PRODS[(a,b)]] = d.get(PRODS[(a,b)],0) + 1
            rows.append((d, 0))
    return rows
EQ = eq_rows()
EQ_RHS_DEN = [1]*NR + [1]*NR + [NC]*NC + [NC]*(NC*(NC-1)//2) + [1]*(NR*(NR-1)//2) + [1]*(NR*NC)
assert len(EQ_RHS_DEN) == len(EQ)
NS = len(EQ); S0 = NP_END; SC = S0 + NS; NV = SC + 1   # SC: slack of canonical rows
def static_ub_rows():
    rows = []
    for j in range(NR):
        for i in range(NC):
            for k in range(NC):
                if i != k: rows.append(({vid(j,i):1, vid(j,k):-1, T:-1}, 0))
    for j in range(NR):
        for i in range(NC):
            if (j,i) != (0,0):
                rows.append(({vid(j,i):1, 0:-1, SC:-1}, 0)); rows.append(({vid(j,i):-1, 0:-1, SC:-1}, 0))
    for j in range(1,NR-1): rows.append(({vid(j+1,0):1, vid(j,0):-1, SC:-1}, 0))
    for i in range(1,NC-1): rows.append(({vid(0,i+1):1, vid(0,i):-1, SC:-1}, 0))
    for r,(d,rhs) in enumerate(EQ):
        s = S0 + r
        rows.append(({**d, s:-1}, ('eq', r, 1))); rows.append(({**{v:-x for v,x in d.items()}, s:-1}, ('eq', r, -1)))
    return rows
STATIC = static_ub_rows()
def mc_rows(lo, hi):
    """McCormick rows; coefficients are products of box bounds (exact dyadics)."""
    rows = []
    for (a,b), w in PRODS.items():
        la, ua, lb, ub_ = lo[a], hi[a], lo[b], hi[b]
        if a == b:
            rows.append(({w:1, a:-(la+ua)}, -la*ua))            # w <= (l+u)x - lu
            for p in (la, ua, (la+ua)/2):
                rows.append(({w:-1, a:2*p}, p*p))                # 2px - p^2 <= w
        else:
            rows.append(({w:-1, b:la, a:lb}, la*lb))             # w >= la*y + lb*x - la*lb
            rows.append(({w:-1, b:ua, a:ub_}, ua*ub_))
            rows.append(({w:1, b:-ua, a:-lb}, -ua*lb))           # w <= ua*y + lb*x - ua*lb
            rows.append(({w:1, b:-la, a:-ub_}, -la*ub_))
    return rows
def var_bounds(lo, hi):
    L = np.zeros(NV); U = np.zeros(NV)
    L[:NU] = lo; U[:NU] = hi; L[T] = 0; U[T] = 2
    for (a,b), w in PRODS.items():
        if a == b:
            L[w] = 0 if lo[a] <= 0 <= hi[a] else min(lo[a]**2, hi[a]**2); U[w] = max(lo[a]**2, hi[a]**2)
        else:
            c = [lo[a]*lo[b], lo[a]*hi[b], hi[a]*lo[b], hi[a]*hi[b]]; L[w] = min(c); U[w] = max(c)
    L[S0:] = 0; U[S0:] = 100   # equality slacks and canonical slack
    return L, U
def rhs_val(rhs):
    if isinstance(rhs, tuple):
        _, r, sg = rhs; return sg * EQ[r][1] / EQ_RHS_DEN[r]
    return rhs
# static part as sparse arrays
def assemble(rows):
    ri, ci, vv, b = [], [], [], []
    for r,(d,rhs) in enumerate(rows):
        for c_,v in d.items(): ri.append(r); ci.append(c_); vv.append(v)
        b.append(rhs_val(rhs))
    return ri, ci, vv, b
ST_ri, ST_ci, ST_vv, ST_b = assemble(STATIC)
NSTAT = len(STATIC)
COST = np.zeros(NV); COST[T] = 1; COST[S0:] = MPEN
def solve(lo, hi):
    mr = mc_rows(lo, hi)
    ri, ci, vv, b = assemble(mr)
    ri = ST_ri + [r+NSTAT for r in ri]; ci = ST_ci + ci; vv = ST_vv + vv; b = ST_b + b
    A = csr_matrix((np.array(vv, float), (ri, ci)), shape=(NSTAT+len(mr), NV))
    L, U = var_bounds(lo, hi)
    res = linprog(COST, A_ub=A, b_ub=np.array(b, float), bounds=np.column_stack([L,U]), method='highs')
    if res.status != 0: return -np.inf, None
    return res.fun, -res.ineqlin.marginals
def linear_infeasible(lo, hi):
    # canonical inequalities contradict the box?  U11 >= |U_ji| needs lo-hi checks; ordering checks
    if any(lo[vid(j,i)] > hi[0] or -hi[vid(j,i)] > hi[0] for j in range(NR) for i in range(NC) if (j,i)!=(0,0)): return True
    if any(lo[vid(j+1,0)] > hi[vid(j,0)] for j in range(1,NR-1)): return True
    if any(lo[vid(0,i+1)] > hi[vid(0,i)] for i in range(1,NC-1)): return True
    return False
def root_box():
    M = float(TARGET)*NR/NC                      # U11 <= n T/(n+1) when W < T
    lo = np.full(NU, -M); hi = np.full(NU, M)
    lo[0] = np.floor(64/np.sqrt(NC))/64          # dyadic <= 1/sqrt(n+1) <= U11
    for j in range(1,NR): lo[vid(j,0)] = 0.0
    return lo, hi
def main():
    RLOC = float(sys.argv[1]); outp = sys.argv[2]
    depth = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    worker = int(sys.argv[4]) if len(sys.argv) > 4 else 0; nw = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    imgs = np.zeros((0, NU))
    lo, hi = root_box()
    # deterministic pre-split to depth 'depth' (widest coord, lower half first), deal subtrees round robin
    roots = [(lo, hi)]
    for _ in range(depth):
        new = []
        for (l,h) in roots:
            q = int(np.argmax(h-l)); mid = 0.5*(l[q]+h[q])
            h1 = h.copy(); h1[q] = mid; l2 = l.copy(); l2[q] = mid
            new += [(l,h1), (l2,h)]
        roots = new
    mine = [k for k in range(len(roots)) if k % nw == worker]
    events = {}; st = dict(lp=0, L=0, B=0, X=0, minw=9.0); t0 = time.time()
    for k in mine:
        ev = []; stack = [roots[k]]
        while stack:
            l, h = stack.pop()
            if linear_infeasible(l, h): ev.append(('X',)); st['X'] += 1; continue
            inside = np.all((l >= imgs - RLOC) & (h <= imgs + RLOC), axis=1)
            if inside.any(): ev.append(('B', int(np.argmax(inside)))); st['B'] += 1; continue
            val, y = solve(l, h); st['lp'] += 1
            if val >= float(TARGET) + 1e-7:
                ev.append(('L', y.astype(np.float64))); st['L'] += 1; continue
            q = int(np.argmax(h-l)); w = h[q]-l[q]; st['minw'] = min(st['minw'], w)
            if w < 1e-4: print("UNRESOLVED", l, h, val); sys.exit(1)
            ev.append(('S', q))
            mid = 0.5*(l[q]+h[q]); h1 = h.copy(); h1[q] = mid; l2 = l.copy(); l2[q] = mid
            stack += [(l2, h), (l, h1)]     # pop order: (l,h1) first
            if st["lp"] % 2000 == 0: print(json.dumps({**st, 'stack': len(stack), 'root': k, 'sec': round(time.time()-t0)}), flush=True)
        events[k] = ev
    st['sec'] = round(time.time()-t0); print("DONE", json.dumps(st), flush=True)
    with open(outp, 'wb') as fh:
        pickle.dump(dict(n=NR, target=str(TARGET), RLOC=RLOC, depth=depth, worker=worker, nw=nw, events=events, imgs=imgs), fh)
if __name__ == "__main__":
    main()
