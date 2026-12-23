"""Feasibility B&B with window RLT (any n; env N_DIM, TARGET).  Question on a box: is there U (n x (n+1), orthonormal
rows, zero row sums, canonical form) with all row widths <= T?  Introduce row minima m_j: m_j <= U_ji <= m_j + T.
LP vars: U, m, same-row products p (incl. squares q), same-column products, y_ji = U_ji m_j, mu_j = m_j^2, slacks.
RLT products of the window constraints:  (U_i-m)(m+T-U_k) >= 0, (U_i-m)(U_k-m) >= 0, (m+T-U_i)(m+T-U_k) >= 0 (i,k incl. i=k).
Objective: sum of slacks (elastic equalities and canonical rows).  If LP value > 0 the box holds no such U.
"""
import os, sys, numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
NR = int(os.environ.get('N_DIM','5')); NC = NR+1; T = float(os.environ.get('TARGET','0.9')); NU = NR*NC
def vid(j,i): return j*NC+i
k = NU
MV = {}
for j in range(NR): MV[j] = k; k += 1
PR = {}
for j in range(NR):
    for i in range(NC):
        for l in range(i, NC): PR[(vid(j,i),vid(j,l))] = k; k += 1
for i in range(NC):
    for j in range(NR):
        for jj in range(j+1, NR): PR[(vid(j,i),vid(jj,i))] = k; k += 1
YV = {}
for j in range(NR):
    for i in range(NC): YV[(j,i)] = k; k += 1
MU = {}
for j in range(NR): MU[j] = k; k += 1
def pr(a,b): return PR[(min(a,b),max(a,b))]
EQ = []
for j in range(NR): EQ.append(({vid(j,i):1 for i in range(NC)}, 0.0))
for j in range(NR): EQ.append(({pr(vid(j,i),vid(j,i)):1 for i in range(NC)}, 1.0))
for i in range(NC): EQ.append(({pr(vid(j,i),vid(j,i)):1 for j in range(NR)}, NR/NC))
for i in range(NC):
    for l in range(i+1, NC): EQ.append(({pr(vid(j,i),vid(j,l)):1 for j in range(NR)}, -1/NC))
for j in range(NR):
    for kk in range(j+1, NR): EQ.append(({pr(vid(j,i),vid(kk,i)):1 for i in range(NC)}, 0.0))
for j in range(NR):
    for l in range(NC):
        d = {}
        for i in range(NC): d[pr(vid(j,i),vid(j,l))] = d.get(pr(vid(j,i),vid(j,l)),0) + 1
        EQ.append((d, 0.0))
for j in range(NR): EQ.append(({YV[(j,i)]:1 for i in range(NC)}, 0.0))     # m_j * rowsum = 0
S0 = k; SC = S0 + len(EQ); NV = SC + 1
ST = []
for j in range(NR):
    for i in range(NC):
        ST.append(({MV[j]:1, vid(j,i):-1, SC:-1}, 0.0))            # m <= U      (elastic)
        ST.append(({vid(j,i):1, MV[j]:-1, SC:-1}, T))              # U <= m + T  (elastic)
for j in range(NR):
    for i in range(NC):
        if (j,i) != (0,0): ST.append(({vid(j,i):1, 0:-1, SC:-1}, 0.0)); ST.append(({vid(j,i):-1, 0:-1, SC:-1}, 0.0))
for j in range(1,NR-1): ST.append(({vid(j+1,0):1, vid(j,0):-1, SC:-1}, 0.0))
for i in range(1,NC-1): ST.append(({vid(0,i+1):1, vid(0,i):-1, SC:-1}, 0.0))
for r,(d,rhs) in enumerate(EQ):
    ST.append(({**d, S0+r:-1}, rhs)); ST.append(({**{v:-x for v,x in d.items()}, S0+r:-1}, -rhs))
# window RLT (linear in lifted vars, independent of box)
def acc(*pairs):
    d = {}
    for v, c in pairs: d[v] = d.get(v, 0) + c
    return d
for j in range(NR):
    m = MV[j]; mu = MU[j]
    for i in range(NC):
        for l in range(i, NC):
            a, b = vid(j,i), vid(j,l); p = pr(a,b); yi, yl = YV[(j,i)], YV[(j,l)]
            # (U_i - m)(U_l - m) >= 0 :  -p + yi + yl - mu <= 0
            ST.append((acc((p,-1),(yi,1),(yl,1),(mu,-1),(SC,-1)), 0.0))
            # (m+T-U_i)(m+T-U_l) >= 0 :  -mu - 2T m + yi + yl + T U_i + T U_l - p <= T^2
            ST.append((acc((mu,-1),(m,-2*T),(yi,1),(yl,1),(a,T),(b,T),(p,-1),(SC,-1)), T*T))
            for (aa, bb, ya, yb) in ((a, b, yi, yl), (b, a, yl, yi)):
                # (U_aa - m)(m + T - U_bb) >= 0 : ya + T U_aa - p - mu - T m + yb >= 0
                ST.append((acc((ya,-1),(yb,-1),(p,1),(mu,1),(m,T),(aa,-T),(SC,-1)), 0.0))
                if a == b: break
def assemble(rows):
    ri, ci, vv, b = [], [], [], []
    for r,(d,rhs) in enumerate(rows):
        for c_,v in d.items(): ri.append(r); ci.append(c_); vv.append(v)
        b.append(rhs)
    return ri, ci, vv, b
STA = assemble(ST); NST = len(ST)
COST = np.zeros(NV); COST[S0:] = 1.0
def mc(lo, hi):
    rows = []
    def bil(w, a, b, la, ua, lb, ub):
        rows.append(({w:-1, b:la, a:lb}, la*lb)); rows.append(({w:-1, b:ua, a:ub}, ua*ub))
        rows.append(({w:1, b:-ua, a:-lb}, -ua*lb)); rows.append(({w:1, b:-la, a:-ub}, -la*ub))
    def sq(w, a, la, ua):
        rows.append(({w:1, a:-(la+ua)}, -la*ua))
        for p in (la, ua, (la+ua)/2): rows.append(({w:-1, a:2*p}, p*p))
    for (a,b), w in PR.items():
        if a == b: sq(w, a, lo[a], hi[a])
        else: bil(w, a, b, lo[a], hi[a], lo[b], hi[b])
    for (j,i), w in YV.items():
        bil(w, vid(j,i), MV[j], lo[vid(j,i)], hi[vid(j,i)], lo[MV[j]], hi[MV[j]])
    for j, w in MU.items(): sq(w, MV[j], lo[MV[j]], hi[MV[j]])
    return rows
def bounds(lo, hi):
    L = np.full(NV, -10.0); U = np.full(NV, 10.0)
    L[:NU+NR] = lo; U[:NU+NR] = hi
    L[S0:] = 0; U[S0:] = 100
    return L, U
def solve(lo, hi):
    mr = mc(lo, hi); ri, ci, vv, b = assemble(mr)
    ri = STA[0] + [r+NST for r in ri]; ci = STA[1] + ci; vv = STA[2] + vv; b = STA[3] + b
    A = csr_matrix((np.array(vv,float),(ri,ci)), shape=(NST+len(mr), NV))
    L, U = bounds(lo, hi)
    res = linprog(COST, A_ub=A, b_ub=np.array(b), bounds=np.column_stack([L,U]), method='highs')
    if res.status != 0: return -np.inf, None
    return res.fun, -res.ineqlin.marginals
def root_box():
    M = T*NR/NC
    lo = np.full(NU+NR, -M); hi = np.full(NU+NR, M)
    lo[0] = np.floor(64/np.sqrt(NC))/64
    for j in range(1,NR): lo[vid(j,0)] = 0.0
    for j in range(NR): lo[NU+j] = -M; hi[NU+j] = 0.0       # m_j in [-M, 0]
    return lo, hi
def linear_infeasible(lo, hi): return False
