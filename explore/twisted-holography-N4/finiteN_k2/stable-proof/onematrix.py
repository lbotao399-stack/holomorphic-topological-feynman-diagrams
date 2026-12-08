"""One-matrix sector (n,0,0;0,0) (= A = C[theta] of B-G App. C), U(N), k flavours, all ghost numbers, mod p.
usage: python3 onematrix.py k N n [p]"""
import sys, time
import paths  # noqa: F401
from holography import bg_words as bw, bg_fast as bf

k, N, n = map(int, sys.argv[1:4])
p = int(sys.argv[4]) if len(sys.argv) > 4 else bf.P1
lam = (n, 0, 0, 0, 0)
alg, _ = bw.n4_letters(2 * n)
t0 = time.time()
ghs = list(range(-2 * n - 2, 1))
r, _ = bf.run_cols(alg, lam, k, N, p, list(range(ghs[0] - 1, ghs[-1] + 2)), 1)
H = {}
for g in ghs:
    if g in r and g + 1 in r:
        h = r[g][0] - r[g][1] - r[g + 1][2] - r[g][2]
        if h:
            H[g] = h
print(f"onematrix k={k} N={N} x^{n} p={p} H_g={H} ({time.time()-t0:.1f}s)", flush=True)
