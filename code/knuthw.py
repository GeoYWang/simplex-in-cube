import sys, numpy as np, time
sys.path.insert(0, __file__.rsplit('/',1)[0])
import bbw as mod
rng = np.random.default_rng(int(sys.argv[1])); ests = []; t0 = time.time(); nlp = 0
for probe in range(int(sys.argv[2])):
    l, h = mod.root_box(); depth = 0; est = 0
    while depth < 60:
        est += 2**depth
        val, y = mod.solve(l, h); nlp += 1
        if val > 1e-6: break
        q = int(np.argmax((h-l)[:mod.NU])); mid = 0.5*(l[q]+h[q])
        if rng.random() < 0.5: h = h.copy(); h[q] = mid
        else: l = l.copy(); l[q] = mid
        depth += 1
    ests.append(est); print(probe, depth, "%.3g" % est, "mean %.3g" % np.mean(ests), "lp/s %.1f" % (nlp/(time.time()-t0)), flush=True)
