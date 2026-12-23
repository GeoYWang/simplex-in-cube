# Empirical test of the local lemma (independent of local4.py's LP code): random feasible U near W0
# (U = W0 expm(K) restricted: rotate in 1^perp), r = ||U - W0||_max <= 0.08  ->  expect W(U) >= 1 + 0.1838 r.
import numpy as np, sys
from scipy.linalg import expm
sys.path.insert(0, __file__.rsplit('/',1)[0])
from sic4 import W0
rng = np.random.default_rng(0); worst = 9; cnt = 0
B = np.linalg.qr(np.hstack([np.ones((5,1)), rng.standard_normal((5,4))]))[0][:,1:]
V0 = W0 @ B                     # 4x4 orthogonal, W0 = V0 B^T
for it in range(200000):
    K = rng.standard_normal((4,4)); K = K - K.T; K *= rng.uniform(1e-4, 0.15)/np.abs(K).max()
    U = expm(K) @ V0 @ B.T if it % 2 else V0 @ expm(K) @ B.T
    r = np.abs(U - W0).max()
    if r > 0.08: continue
    cnt += 1; W = (U.max(1) - U.min(1)).max()
    worst = min(worst, (W - 1)/r)
print("samples", cnt, "min (W-1)/r =", worst, "(lemma claims >= 0.1838)")
