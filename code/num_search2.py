# Faster numerical search (vectorised constraints + analytic Jacobians): largest regular n-simplex in the unit n-cube.
# Variables V (n x n, orthogonal), t.  U = V B^T (B orthonormal basis of 1^perp).  Minimise t s.t. t >= U_ji - U_jk.
import numpy as np, sys, time
from scipy.optimize import minimize
def run(n, trials, seed, tlimit):
    rng = np.random.default_rng(seed); N = n+1
    B = np.linalg.qr(np.hstack([np.ones((N,1)), rng.standard_normal((N,n))]))[0][:,1:]
    I, K = np.array([(i,k) for i in range(N) for k in range(N) if i != k]).T
    Dm = B[I] - B[K]                       # (#pairs, n): row differences of B
    iu = np.triu_indices(n)
    best = (9, None); t0 = time.time(); stats = dict(trials=0, ok=0, hits=0); Ws = []
    for t in range(trials):
        if time.time() - t0 > tlimit: break
        V = np.linalg.qr(rng.standard_normal((n,n)))[0]
        U0 = V @ B.T; x0 = np.concatenate([V.ravel(), [max(U0.max(1)-U0.min(1))]])
        def ceq(x):
            V = x[:-1].reshape(n,n); return (V.T@V - np.eye(n))[iu]
        def ceq_j(x):
            V = x[:-1].reshape(n,n); J = np.zeros((len(iu[0]), n*n+1))
            for r,(p,q) in enumerate(zip(*iu)):
                G = np.zeros((n,n)); G[:,q] += V[:,p]; G[:,p] += V[:,q]
                J[r,:-1] = G.ravel()
            return J
        def cin(x):
            V = x[:-1].reshape(n,n); return (x[-1] - V @ Dm.T).ravel()      # (n, #pairs)
        def cin_j(x):
            P = Dm.shape[0]; J = np.zeros((n*P, n*n+1))
            for j in range(n): J[j*P:(j+1)*P, j*n:(j+1)*n] = -Dm
            J[:, -1] = 1; return J
        r = minimize(lambda x: x[-1], x0, jac=lambda x: np.eye(n*n+1)[-1], method='SLSQP',
                     constraints=[{'type':'eq','fun':ceq,'jac':ceq_j},{'type':'ineq','fun':cin,'jac':cin_j}],
                     options={'maxiter':1000,'ftol':1e-14})
        stats['trials'] += 1
        V = r.x[:-1].reshape(n,n)
        if np.abs(V.T@V-np.eye(n)).max() > 1e-8: continue
        stats['ok'] += 1
        U = V @ B.T; W = max(U.max(1)-U.min(1)); Ws.append(W)
        if W < best[0] - 1e-10:
            best = (W, U); print(t, "W=%.13f s=%.13f" % (W, np.sqrt(2)/W), round(time.time()-t0), flush=True)
    stats['hits'] = int(sum(w < best[0] + 1e-8 for w in Ws)); stats['sec'] = round(time.time()-t0)
    print('STATS', stats, flush=True)
    return best
if __name__ == "__main__":
    n, tr, seed, tl = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    W, U = run(n, tr, seed, tl)
    np.set_printoptions(precision=12, suppress=True, linewidth=250)
    print("BEST n=%d W=%.14f s=%.14f" % (n, W, np.sqrt(2)/W)); print(U)
    np.save("/home/user/sic/best2_%d_s%d.npy" % (n, seed), U)
