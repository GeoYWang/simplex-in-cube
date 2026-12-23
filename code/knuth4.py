import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/',1)[0])
import importlib
mod = importlib.import_module(sys.argv[1]) if len(sys.argv) > 1 else importlib.import_module('bb4')
from sic4 import W0, canonical_images
imgs = np.array([Y.ravel() for Y in canonical_images(W0)]); RLOC = 0.08
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
ests = []
for probe in range(int(sys.argv[3]) if len(sys.argv) > 3 else 30):
    l, h = mod.root_box(); depth = 0; est = 0
    while True:
        est += 2**depth
        if hasattr(mod, 'propagate'):
            r = mod.propagate(l, h)
            if r is None: break
            l, h = r
        if mod.linear_infeasible(l, h): break
        if np.all((l >= imgs - RLOC) & (h <= imgs + RLOC), axis=1).any(): break
        val, y = mod.solve(l, h)
        if val >= 1 + 1e-7: break
        q = int(np.argmax(h-l)); mid = 0.5*(l[q]+h[q])
        if rng.random() < 0.5: h = h.copy(); h[q] = mid
        else: l = l.copy(); l[q] = mid
        depth += 1
    ests.append(est); print(probe, depth, est, "running mean %.3g" % np.mean(ests), flush=True)
