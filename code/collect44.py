# collect numerically optimal U for n=4 (m=4), canonicalize under S5 (cols) x B4 (signed row perms)
import numpy as np, itertools, sys
sys.path.insert(0,'/mnt/project-files/open-problems/simplex-in-cube/code')
from num_search import *
from scipy.optimize import minimize
m=n=4
rng=np.random.default_rng(1)
P=np.eye(5)-1/5
pairs=[(i,k) for i in range(5) for k in range(5) if i!=k]
sols=[]
for t in range(300):
    B=np.linalg.qr(np.hstack([np.ones((5,1)),rng.standard_normal((5,4))]))[0][:,1:]
    V=np.linalg.qr(rng.standard_normal((4,4)))[0]
    U0=V@B.T; W0=max(U0.max(1)-U0.min(1))
    x0=np.concatenate([V.ravel(),[W0]])
    up=lambda x:x[:-1].reshape(4,4)
    cons=[{'type':'eq','fun':lambda x:(up(x).T@up(x)-np.eye(4))[np.triu_indices(4)]},
          {'type':'ineq','fun':lambda x:np.array([x[-1]-((up(x)@B.T)[j,i]-(up(x)@B.T)[j,k]) for j in range(4) for (i,k) in pairs])}]
    r=minimize(lambda x:x[-1],x0,constraints=cons,method='SLSQP',options={'maxiter':800,'ftol':1e-14})
    U=up(r.x)@B.T
    W=max(U.max(1)-U.min(1))
    if abs(W-1)<1e-7: sols.append(U)
print(len(sols),"optimal of 300")
def canon(U):
    best=None
    for perm in itertools.permutations(range(5)):
        X=U[:,perm]
        # sign rows so that... use sorted rows with sign choice lexicographic
        rows=[]
        for r in X:
            r1=np.round(r,6); r2=np.round(-r,6)
            rows.append(max(tuple(r1),tuple(r2)))
        key=tuple(sorted(rows))
        if best is None or key>best: best=key
    return best
classes={}
for U in sols:
    k=canon(U); classes.setdefault(k,0); classes[k]+=1
print(len(classes),"classes")
for k,c in list(classes.items())[:10]:
    print(c); print(np.array(k))
