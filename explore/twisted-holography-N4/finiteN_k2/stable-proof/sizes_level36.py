"""dim V_{T,g} of the BG complex in the O_1 sector (6,6,6;0,0), level 36, k = 1, 2 (generating functions of bg_sizes).
usage: python3 sizes_level36.py k"""
import sys, time
import paths  # noqa: F401
from holography import bg_words as bw, bg_sizes as bs
k = int(sys.argv[1]); N = 2; lam = (6, 6, 6, 0, 0)
alg, _ = bw.n4_letters(36)
t0 = time.time()
ghs = list(range(-12, -5))
d = bs.chain_dims(alg, lam, k, ghs, N)
T = ((N,) * k, (N,) * k)
print(f"k={k} N=2 (6,6,6;0,0) level 36: " + "  ".join(f"g{g}:{int(d[(T[0], T[1], g)]):.3e}" for g in ghs) + f"  ({time.time()-t0:.1f}s)")
