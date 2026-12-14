"""Permanent test: the permutation test is calibrated under the null and has power under a planted shift."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import primary as P
rng = np.random.default_rng(0)
def fake(shift, n=58, k=50):
    return [(i, i, rng.rayleigh() + shift, rng.rayleigh(size=k)) for i in range(n)]
ps = [P.perm_test(fake(0.0), n=2000, seed=s)[1] for s in range(200)]
frac = np.mean(np.array(ps) < 0.05)
print("null: frac p<0.05 =", frac); assert 0.02 < frac < 0.09, frac
p1 = P.perm_test(fake(1.0), n=20000)[1]; print("shift 1.0 sigma: p =", p1); assert p1 < 0.001
print("PASS")
