# Knuth tree-size estimate for bbn.py (env N_DIM, TARGET).  Usage: python3 knuthn.py seed probes
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/',1)[0])
import bbn as mod
rng = np.random.default_rng(int(sys.argv[1])); ests = []
for probe in range(int(sys.argv[2])):
    l, h = mod.root_box(); depth = 0; est = 0
    while depth < 60:
        est += 2**depth
        if mod.linear_infeasible(l, h): break
        val, y = mod.solve(l, h)
        if val >= float(mod.TARGET) + 1e-7: break
        q = int(np.argmax(h-l)); mid = 0.5*(l[q]+h[q])
        if rng.random() < 0.5: h = h.copy(); h[q] = mid
        else: l = l.copy(); l[q] = mid
        depth += 1
    ests.append(est); print(probe, depth, "%.3g" % est, "mean %.3g" % np.mean(ests), flush=True)
