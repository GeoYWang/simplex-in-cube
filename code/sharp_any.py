# First-order sharpness test (floating point, NOT rigorous) at a numerical optimum U (n x (n+1)):
# min over tangent directions E (row sums 0, sym(U E^T)=0, sym(U^T E)=0, ||E||_max=1) of max over active pairs
# (E_ji - E_jk).  Positive value => strict local minimum of the max-width (sharp).  Usage: sharp_any.py file.npy
import sys, numpy as np
from scipy.optimize import linprog
U = np.load(sys.argv[1]); n, N = U.shape
W = (U.max(1)-U.min(1)).max()
act = [(j,i,k) for j in range(n) for i in range(N) for k in range(N) if abs(U[j,i]-U[j,k]-W) < 1e-7]
nv = n*N + 1; T = n*N
vid = lambda j,i: j*N+i
Aeq, beq = [], []
for j in range(n):
    r = np.zeros(nv); r[[vid(j,i) for i in range(N)]] = 1; Aeq.append(r); beq.append(0)
for j in range(n):
    for k in range(j, n):
        r = np.zeros(nv)
        for i in range(N): r[vid(k,i)] += U[j,i]; r[vid(j,i)] += U[k,i]
        Aeq.append(r); beq.append(0)
for i in range(N):
    for l in range(i, N):
        r = np.zeros(nv)
        for j in range(n): r[vid(j,l)] += U[j,i]; r[vid(j,i)] += U[j,l]
        Aeq.append(r); beq.append(0)
Aub = []
for (j,i,k) in act:
    r = np.zeros(nv); r[vid(j,i)] = 1; r[vid(j,k)] = -1; r[T] = -1; Aub.append(r)
best = 9
for p in range(n):
    for q in range(N):
        for sg in (1,-1):
            r = np.zeros(nv); r[vid(p,q)] = 1
            res = linprog(np.eye(nv)[T], A_ub=np.array(Aub), b_ub=np.zeros(len(Aub)), A_eq=np.array(Aeq+[r]), b_eq=np.array(beq+[sg]),
                          bounds=[(-1,1)]*(n*N)+[(-10,10)], method='highs')
            if res.status == 0: best = min(best, res.fun)
print("n=%d active pairs %d  min over facets of max active increment (R=0): %.6g" % (n, len(act), best))
