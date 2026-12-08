"""Full Budzik-Gaiotto relative complex on s distinct letters (Q = 0): Delta-cohomology by ghost number.
usage: python3 multilinear_bg.py k N parities   (parities: string of 0/1, one per letter)"""
import sys, time
import paths  # noqa: F401
from holography import bg_fast as bf
from holography.bg_words import LetterAlgebra


# Five weight components (kernel format). Up to five letters: unit vectors. Six or seven letters:
# components 0 and 1 carry two letters of weights 2 and 3 (5 = 2 + 3 is the only decomposition).
LAYOUT = {s: [(i, 1) for i in range(s)] for s in range(1, 6)}
LAYOUT[6] = [(0, 2), (0, 3), (1, 1), (2, 1), (3, 1), (4, 1)]
LAYOUT[7] = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 1), (3, 1), (4, 1)]


def sector(s):
    lam = [0] * 5
    for c, v in LAYOUT[s]:
        lam[c] += v
    return tuple(lam)


def letters(par):
    s = len(par)
    w = [tuple(v if j == c else 0 for j in range(5)) for c, v in LAYOUT[s]]
    return LetterAlgebra([f"L{i}" for i in range(s)], w, [int(p) for p in par], [int(p) for p in par], [[] for _ in range(s)])


if __name__ == "__main__":
    k, N, par = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    alg = letters(par)
    s = len(par)
    t0 = time.time()
    lam = sector(s)
    ghs = list(range(-2 * s - 2 * k * N - 2, s + 2))
    r, _ = bf.run_cols(alg, lam, k, N, bf.P1, list(range(ghs[0] - 1, ghs[-1] + 2)), 1)
    H = {}
    for g in ghs:
        if g not in r or g + 1 not in r:
            continue
        dimV, rS, rdprev = r[g]
        h = dimV - rS - r[g + 1][2] - rdprev
        if h:
            H[g] = h
    print(f"k={k} N={N} par={par} H={H} ({time.time()-t0:.1f}s)")
