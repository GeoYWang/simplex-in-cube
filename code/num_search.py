# Numerical search: largest regular m-simplex in unit n-cube.
# Vertices e_0..e_m of R^{m+1} (edge sqrt2). Need n x (m+1) matrix U with rows u_j in 1^perp,
# U^T U restricted... : columns of U^T... Condition: the map x -> U x is an isometry on 1^perp, i.e. U^T U = P (projector onto 1^perp)
# Width of row j: max_i U_ji - min_i U_ji ; s = sqrt2 / max_j width_j.
import numpy as np, sys
from scipy.optimize import minimize
def run(m,n,trials,seed=0):
    rng=np.random.default_rng(seed)
    P=np.eye(m+1)-np.ones((m+1,m+1))/(m+1)
    best=(9,None)
    pairs=[(i,k) for i in range(m+1) for k in range(m+1) if i!=k]
    for t in range(trials):
        # random isometry: U = V B^T where B orthonormal basis of 1perp (m+1 x m), V random n x m with orthonormal columns
        B=np.linalg.qr(np.hstack([np.ones((m+1,1)),rng.standard_normal((m+1,m))]))[0][:,1:]
        V=np.linalg.qr(rng.standard_normal((n,m)))[0]
        U0=V@B.T
        W0=max(U0.max(1)-U0.min(1))
        x0=np.concatenate([V.ravel(),[W0]])
        def unpack(x): return x[:-1].reshape(n,m)
        cons=[{'type':'eq','fun':lambda x: (unpack(x).T@unpack(x)-np.eye(m))[np.triu_indices(m)]},
              {'type':'ineq','fun':lambda x: np.array([x[-1]-((unpack(x)@B.T)[j,i]-(unpack(x)@B.T)[j,k]) for j in range(n) for (i,k) in pairs])}]
        r=minimize(lambda x:x[-1],x0,constraints=cons,method='SLSQP',options={'maxiter':500,'ftol':1e-12})
        V=unpack(r.x); U=V@B.T
        if np.abs(V.T@V-np.eye(m)).max()>1e-7: continue
        W=max(U.max(1)-U.min(1))
        if W<best[0]-1e-10:
            best=(W,U); print(t,"W=%.12f s=%.12f"%(W,np.sqrt(2)/W),flush=True)
    return best
if __name__=="__main__":
    m,n,tr=map(int,sys.argv[1:4])
    W,U=run(m,n,tr)
    np.set_printoptions(precision=10,suppress=True,linewidth=200)
    print("BEST m=%d n=%d W=%.14f s=%.14f"%(m,n,W,np.sqrt(2)/W)); print(U)
    np.save("/home/user/sic_best_%d_%d.npy"%(m,n),U)
