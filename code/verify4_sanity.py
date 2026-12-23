# Sanity checks for verify4.py: on 300 replayed LP leaves, (a) zero duals must fail; (b) duals of a *different* leaf
# should mostly fail; (c) the true duals pass.  Usage: python3 verify4_sanity.py run.pkl
import sys, pickle, random
sys.path.insert(0, __file__.rsplit('/',1)[0])
import verify4 as V
D = pickle.load(open(sys.argv[1],'rb')); ev = D['events'][0]
lo, hi = V.root_box(); stack = [(lo,hi)]; it = iter(ev); leaves = []
while stack:
    l, h = stack.pop(); e = next(it)
    if e[0] == 'S':
        q = e[1]; mid = (l[q]+h[q])/2; h1 = list(h); h1[q] = mid; l2 = list(l); l2[q] = mid; stack += [(l2,h),(l,h1)]
    elif e[0] == 'L': leaves.append((l, h, e[1]))
random.seed(0); sample = random.sample(leaves, 300)
ok_true = sum(V.lp_bound(l,h,y) > 1 for l,h,y in sample)
ok_zero = sum(V.lp_bound(l,h,0*y) > 1 for l,h,y in sample)
ok_swap = sum(V.lp_bound(l,h,sample[(k+1)%300][2]) > 1 for k,(l,h,y) in enumerate(sample))
print("of 300 leaves: pass with true duals", ok_true, "| with zero duals", ok_zero, "| with another leaf's duals", ok_swap)
