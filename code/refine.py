# Refine a numerical optimum to high precision (Gauss-Newton in mpmath on: UU^T=I, row sums 0, active width
# equations U_ji - U_jk = W), then try to identify W and s = sqrt2/W as algebraic numbers.  Usage: refine.py file.npy
import sys, numpy as np, mpmath as mp
mp.mp.dps = 60
U0 = np.load(sys.argv[1]); n, N = U0.shape
W0 = (U0.max(1) - U0.min(1)).max()
act = [(j,i,k) for j in range(n) for i in range(N) for k in range(N) if abs(U0[j,i]-U0[j,k]-W0) < 1e-7]
print("n", n, "active pairs", len(act))
x = [mp.mpf(float(v)) for v in U0.ravel()] + [mp.mpf(float(W0))]
def F(x):
    U = [[x[j*N+i] for i in range(N)] for j in range(n)]; W = x[-1]; out = []
    for j in range(n):
        for k in range(j, n): out.append(mp.fsum(U[j][i]*U[k][i] for i in range(N)) - (1 if j==k else 0))
    for j in range(n): out.append(mp.fsum(U[j]))
    for (j,i,k) in act: out.append(U[j][i] - U[j][k] - W)
    return out
for it in range(30):
    f = mp.matrix(F(x)); nv = len(x)
    J = mp.matrix(len(f), nv); h = mp.mpf(10)**-30
    # analytic Jacobian
    row = 0
    for j in range(n):
        for k in range(j, n):
            for i in range(N):
                J[row, j*N+i] += x[k*N+i]; J[row, k*N+i] += x[j*N+i]
            row += 1
    for j in range(n):
        for i in range(N): J[row, j*N+i] = 1
        row += 1
    for (j,i,k) in act:
        J[row, j*N+i] = 1; J[row, j*N+k] = -1; J[row, nv-1] = -1; row += 1
    # least-squares step via normal equations (min-norm through J J^T)
    JJt = J*J.T
    try:
        lam = mp.lu_solve(JJt + mp.eye(len(f))*mp.mpf(10)**-50, f)
    except ZeroDivisionError:
        print("singular"); break
    dx = J.T*lam
    x = [x[t] - dx[t] for t in range(nv)]
    res = mp.norm(mp.matrix(F(x)))
    if it % 5 == 0 or res < mp.mpf(10)**-55: print(it, mp.nstr(res, 5))
    if res < mp.mpf(10)**-55: break
W = x[-1]; s = mp.sqrt(2)/W
print("W =", mp.nstr(W, 50)); print("s =", mp.nstr(s, 50))
for deg in (2,4,6,8,12,16):
    p = mp.findpoly(s, deg, maxcoeff=10**7)
    if p: print("findpoly s deg<=%d:" % deg, p); break
for deg in (2,4,6,8,12,16):
    p = mp.findpoly(W**2, deg, maxcoeff=10**7)
    if p: print("findpoly W^2 deg<=%d:" % deg, p); break
