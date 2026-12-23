"""Second, independent B&B proof for n=4 with the window-RLT feasibility LP of bbw.py (T = 1) plus the local balls
of local4.py (R = 0.08).  A box is excluded if the LP (sum of slacks) has value > 0, or if it lies in a ball.
Usage: N_DIM=4 TARGET=1 python3 bbw4.py out.pkl
"""
import sys, time, json, pickle, numpy as np
sys.path.insert(0, __file__.rsplit('/',1)[0])
import bbw
from sic4 import W0, canonical_images
assert bbw.NR == 4 and bbw.T == 1.0
imgs = np.array([Y.ravel() for Y in canonical_images(W0)]); R = 0.08
lo, hi = bbw.root_box()
stack = [(lo, hi)]; ev = []; st = dict(lp=0, L=0, B=0, minw=9.0); t0 = time.time()
while stack:
    l, h = stack.pop()
    if np.all((l[:20] >= imgs - R) & (h[:20] <= imgs + R), axis=1).any(): ev.append(('B',)); st['B'] += 1; continue
    val, y = bbw.solve(l, h); st['lp'] += 1
    if val > 1e-7: ev.append(('L', y)); st['L'] += 1; continue
    q = int(np.argmax((h-l)[:20])); w = h[q]-l[q]; st['minw'] = min(st['minw'], w)
    if w < 1e-4: print("UNRESOLVED", repr(l.tolist()), repr(h.tolist()), val); sys.exit(1)
    ev.append(('S', q)); mid = 0.5*(l[q]+h[q]); h1 = h.copy(); h1[q] = mid; l2 = l.copy(); l2[q] = mid
    stack += [(l2, h), (l, h1)]
    if st['lp'] % 1000 == 0: print(json.dumps({**st, 'stack': len(stack), 'sec': round(time.time()-t0)}), flush=True)
st['sec'] = round(time.time()-t0); print("DONE", json.dumps(st), flush=True)
pickle.dump(dict(events=ev, R=R), open(sys.argv[1], 'wb'))
