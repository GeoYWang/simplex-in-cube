"""Local lemma around W0 (n=4).  For orthonormal-row, zero-row-sum U with 0 < r = ||U-W0||_max <= R:
W(U) >= 1 + r*tau0 with tau0 > 0, hence W(U) > 1.  Proof: D=U-W0, E=D/r, ||E||_max=1, some E_pq = +-1.
Row ranges: range_j(U) >= U_ji - U_jk = 1 + r(E_ji - E_jk) for active pairs (W0_ji - W0_jk = 1).
Constraints: row sums of E = 0; W0 D^T + D W0^T = -D D^T  -> |sym2(W0 E^T)_jk| <= 5 r;
W0^T D + D^T W0 = -D^T D -> |(W0^T E + E^T W0)_il| <= 4 r.  LP per facet; rigorous via interval weak duality.
Usage: python3 local4.py R
"""
import sys, numpy as np
from scipy.optimize import linprog
import mpmath
from mpmath import iv
iv.dps = 40
sys.path.insert(0, __file__.rsplit('/',1)[0])
NR, NC = 4, 5
def Wexact():
    s5 = iv.sqrt(iv.mpf(5)); c = 1/s5; a = (5+s5)/20
    return [[c] + [(1 if k==j else 0) - a for k in range(4)] for j in range(4)]
def build(Wn, R, p, q, sg):
    # variables: E (20) row-major, tau ; returns lists of (coef dict, rhs) for <= and == rows, as functions of W entries
    nv = 21; T = 20
    vid = lambda j,i: j*NC+i
    ub, eq = [], []
    act = [(j,i,k) for j in range(NR) for i in range(NC) for k in range(NC) if abs(Wn[j][i]-Wn[j][k]-1) < 1e-9]
    for (j,i,k) in act:   # E_ji - E_jk - tau <= 0
        ub.append(({vid(j,i):1, vid(j,k):-1, T:-1}, 0))
    for j in range(NR): eq.append(({vid(j,i):1 for i in range(NC)}, 0))
    eq.append(({vid(p,q):1}, sg))
    for j in range(NR):
        for k in range(j, NR):
            d = {}
            for i in range(NC):
                d[vid(k,i)] = d.get(vid(k,i),0) + Wn[j][i]
                d[vid(j,i)] = d.get(vid(j,i),0) + Wn[k][i]
            ub.append((d, 5*R)); ub.append(({v:-x for v,x in d.items()}, 5*R))
    for i in range(NC):
        for l in range(i, NC):
            d = {}
            for j in range(NR):
                d[vid(j,l)] = d.get(vid(j,l),0) + Wn[j][i]
                d[vid(j,i)] = d.get(vid(j,i),0) + Wn[j][l]
            ub.append((d, 4*R)); ub.append(({v:-x for v,x in d.items()}, 4*R))
    lo = [-1]*20 + [-10]; hi = [1]*20 + [10]
    return nv, ub, eq, lo, hi, len(act)
def solve_float(Wf, R, p, q, sg):
    nv, ub, eq, lo, hi, na = build(Wf, R, p, q, sg)
    A = np.zeros((len(ub), nv)); b = np.zeros(len(ub))
    for r,(d,rh) in enumerate(ub):
        for v,x in d.items(): A[r,v] = float(x)
        b[r] = rh
    Ae = np.zeros((len(eq), nv)); be = np.zeros(len(eq))
    for r,(d,rh) in enumerate(eq):
        for v,x in d.items(): Ae[r,v] = float(x)
        be[r] = rh
    cvec = np.zeros(nv); cvec[20] = 1
    res = linprog(cvec, A_ub=A, b_ub=b, A_eq=Ae, b_eq=be, bounds=list(zip(lo,hi)), method='highs')
    return res
def rigorous_bound(Wi, R, p, q, sg, y, z):
    """interval weak duality: for feasible x, c.x >= min_box (c + A^T y + Ae^T z).x - y.b - z.be  (y>=0, z free)"""
    nv, ub, eq, lo, hi, na = build(Wi, R, p, q, sg)
    coef = [iv.mpf(0)]*nv; coef[20] = iv.mpf(1); const = iv.mpf(0)
    for (d,rh),yy in zip(ub, y):
        yy = iv.mpf(max(float(yy),0.0))
        for v,x in d.items(): coef[v] += yy*x
        const -= yy*rh
    for (d,rh),zz in zip(eq, z):
        zz = iv.mpf(float(zz))
        for v,x in d.items(): coef[v] += zz*x
        const -= zz*rh
    tot = const
    for v in range(nv):
        cv = coef[v]
        tot += iv.mpf(min((cv*lo[v]).a, (cv*hi[v]).a))  # lower endpoint of min(c*l, c*u)
    return tot.a
def facet_max(Wf, Wi, R, p, q, sg):
    """rigorous upper bound on max sg*E_pq without the facet equation (eq row index NR is the facet row)"""
    nv, ub, eq, lo, hi, na = build(Wf, R, p, q, sg)
    eq = eq[:NR]
    A = np.array([[float(d.get(v,0)) for v in range(nv)] for d,_ in ub]); b = np.array([float(r) for _,r in ub])
    Ae = np.array([[float(d.get(v,0)) for v in range(nv)] for d,_ in eq]); be = np.zeros(len(eq))
    cvec = np.zeros(nv); cvec[p*NC+q] = -sg
    res = linprog(cvec, A_ub=A, b_ub=b, A_eq=Ae, b_eq=be, bounds=list(zip(lo,hi)), method='highs')
    y = -res.ineqlin.marginals; z = -res.eqlin.marginals
    nv, ubi, eqi, lo, hi, na = build(Wi, R, p, q, sg); eqi = eqi[:NR]
    coef = [iv.mpf(0)]*nv; coef[p*NC+q] = iv.mpf(-sg); const = iv.mpf(0)
    for (d,rh),yy in zip(ubi, y):
        yy = iv.mpf(max(float(yy),0.0))
        for v,x in d.items(): coef[v] += yy*x
        const -= yy*rh
    for (d,rh),zz in zip(eqi, z):
        zz = iv.mpf(float(zz))
        for v,x in d.items(): coef[v] += zz*x
    tot = const
    for v in range(nv):
        cv = coef[v]; tot += iv.mpf(min((cv*lo[v]).a, (cv*hi[v]).a))
    return float(-tot.a)   # max sg*E_pq <= -min(-sg*E_pq)

if __name__ == "__main__":
    R = float(sys.argv[1]) if len(sys.argv) > 1 else 0.0
    from sic4 import W0
    Wf = W0.tolist(); Wi = Wexact()
    worst = 9; worst_rig = 9
    for p in range(NR):
        for q in range(NC):
            for sg in (1,-1):
                res = solve_float(Wf, R, p, q, sg)
                if res.status == 2:
                    ub_ = facet_max(Wf, Wi, R, p, q, sg)
                    print("facet",p,q,sg,"infeasible; rigorous max sg*E_pq <= %.6f" % ub_)
                    if not ub_ < 1: worst_rig = -9
                    continue
                if res.status != 0: worst = -9; continue
                y = -res.ineqlin.marginals; z = -res.eqlin.marginals
                rb = rigorous_bound(Wi, R, p, q, sg, y, z)
                worst = min(worst, res.fun); worst_rig = min(worst_rig, float(rb))
    print("R=%g  min float tau=%.6g  min rigorous tau >= %.6g" % (R, worst, worst_rig))
