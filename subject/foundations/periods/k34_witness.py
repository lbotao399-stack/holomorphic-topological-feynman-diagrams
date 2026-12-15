"""K_{3,4} is the normal form of an admissible graph at (H, 0, 6), H = 2..16 (checked here), all H >= 2.

Gamma = K_{3,4} with chain lengths a_e (sum a_e = 6H + 1, 1 <= a_e <= H, as even as possible);
admissible <=> f(Q) = H|Q| - H - 1 + sum_{e in S[Q]} c(a_e) >= 0 for all Q, |Q| >= 2
(c(1) = 1 - H, c(a) = min(0, a - H)), atlas_lib docstring; independent check: htk _check_admissible.
nf(Gamma) = K_{3,4} (series moves only; K_{3,4} simple, delta >= 3).
H >= 17: 1 <= a_e <= H gives c(a_e) = a_e - H; Q spanning K_{a,b}, k = ab induced edges, h = (a-1)(b-1);
  f(Q) = sum_{S[Q]} a_e - H h - 1 >= k a_min - H h - 1, a_min = floor((6H+1)/12) >= (6H-10)/12;
  (a,b) = (3,4): sum = 6H+1, f = 0; (3,3): 9 a_min - 4H - 1 >= H/2 - 17/2 >= 0; (2,4): 8 a_min - 3H - 1 >= H - 23/3 > 0;
  (2,3),(3,2): 6 a_min - 2H - 1 >= H - 6 > 0; (2,2): 4 a_min - H - 1 >= H - 13/3 > 0; h = 0: f = sum a_e - 1 >= 0.
"""
import itertools
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "subject" / "atlas"))
sys.path.insert(0, str(REPO / "code"))
sys.path.insert(0, str(HERE))

import atlas_lib as A  # noqa: E402
from check_atlas_ring import nf  # noqa: E402

K34 = [(a, b) for a in range(3) for b in range(3, 7)]


def f_ok(D, lengths):
    c = [1 - D if a == 1 else min(0, a - D) for a in lengths]
    for q in range(2, 8):
        for Q in itertools.combinations(range(7), q):
            ins = [i for i, (a, b) in enumerate(K34) if a in Q and b in Q]
            if ins and D * q - D - 1 + sum(c[i] for i in ins) < 0:
                return False
    return True


def main():
    _, k34cert = nf(7, K34)
    for H in range(2, 17):
        N = 6 * H + 1
        base, extra = divmod(N, 12)
        lengths = [base + (1 if i < extra else 0) for i in range(12)]
        assert sum(lengths) == N and max(lengths) <= H and min(lengths) >= 1
        nv, edges, _ = A.subdivide(7, K34, lengths)
        ok1 = f_ok(H, lengths)
        ok2 = A.branch_check(H, nv, edges)
        core = nf(nv, edges)
        print("H=%d n=6 |V|=%d (=(H-1)6+2: %s) |I|=%d lengths=%s f(Q)>=0: %s _check_admissible: %s nf=K34: %s" % (
            H, nv, nv == (H - 1) * 6 + 2, len(edges), lengths, ok1, ok2, core[1] == k34cert))


if __name__ == "__main__":
    main()
