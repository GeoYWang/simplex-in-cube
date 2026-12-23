"""Common definitions for n=4: regular 4-simplex in the unit 4-cube.
U: 4x5 real matrix, rows orthonormal, row sums 0 (equivalently [1/sqrt5 * 1; U] is orthogonal 5x5).
Width W(U) = max_j (max_i U_ji - min_i U_ji).  Largest edge s = sqrt2 / min_U W(U).
Optimum (claimed): W0 = [c*1 | I - a J], c = 1/sqrt5, a = (5+sqrt5)/20, W(W0)=1, s=sqrt2.
"""
import numpy as np, itertools
c0 = 1/np.sqrt(5); a0 = (5+np.sqrt(5))/20
W0 = np.hstack([np.full((4,1), c0), np.eye(4) - a0*np.ones((4,4))])
NR, NC = 4, 5
def width(U): return float(np.max(U.max(1)-U.min(1)))
def canonical_ok(U, tol=1e-9):
    M = np.abs(U).max()
    if U[0,0] < M - tol: return False
    if any(U[j,0] < -tol for j in range(1,4)): return False
    if not (U[1,0] >= U[2,0]-tol and U[2,0] >= U[3,0]-tol): return False
    if not all(U[0,i] >= U[0,i+1]-tol for i in range(1,4)): return False
    return True
def orbit(Wm):
    out = []
    for cp in itertools.permutations(range(5)):
        X = Wm[:, cp]
        for rp in itertools.permutations(range(4)):
            for sg in itertools.product([1,-1], repeat=4):
                Y = np.array(sg)[:,None]*X[list(rp)]
                out.append(Y)
    return out
def canonical_images(Wm, tol=1e-9):
    imgs = []
    for Y in orbit(Wm):
        if canonical_ok(Y, tol) and not any(np.abs(Y-Z).max() < 1e-9 for Z in imgs):
            imgs.append(Y)
    return imgs
if __name__ == "__main__":
    print(width(W0), np.abs(W0@W0.T-np.eye(4)).max(), np.abs(W0.sum(1)).max())
    im = canonical_images(W0); print(len(im), "canonical images")
    for Y in im: print(np.round(Y,4))
