"""SU(2) H(Q_0) in charge sector box at letter numbers ells (default: the d_r target of O_0, l = 8-m).
Usage: python3 s2_targets.py m p [ells] [box]
Exact mod-p ranks: Q_0 images lie in C_{l+1}; restricted to the pivot (witness) columns of a basis of C_{l+1},
the restriction is injective, so rank = rank of a dense d_l x d_{l+1} nmod_mat.
dim C_l: Cartan-weight count (s1_spin_counts.counts) = size of the trace-product basis (asserted)."""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import su2lib as S  # noqa: E402
import s1_spin_counts as C  # noqa: E402

m = int(sys.argv[1])
p = int(sys.argv[2]) if len(sys.argv) > 2 else S.P1
ells = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 and sys.argv[3] else [8 - m]
box = tuple(int(x) for x in sys.argv[4].split(",")) if len(sys.argv) > 4 else (4 - m, 4 - m, 4 - m, m, m)
bx = S.Box(box)
cart = C.counts(box, False)
t0 = time.time()
need = sorted({l for e in ells for l in (e - 1, e, e + 1)})
bases, wit = {}, {}
for ell in need:
    if cart.get(ell, 0) == 0:
        bases[ell], wit[ell] = [], []
        continue
    b, span = S.invariant_basis(bx, ell, p)
    assert len(b) == cart[ell], (ell, len(b), cart[ell])
    bases[ell], wit[ell] = b, S.witness_columns(span)
    print("basis", ell, len(b), round(time.time() - t0, 1), flush=True)
ranks = {}
for ell in need[:-1]:
    if not bases[ell] or not bases[ell + 1]:
        ranks[ell] = 0
        continue
    imgs = [bx.Q0(ws) for ws, _ in bases[ell]]
    ranks[ell] = S.restricted_rank(imgs, wit[ell + 1], p)
    print("rank Q0 on C_%d" % ell, ranks[ell], round(time.time() - t0, 1), flush=True)
H = {e: len(bases[e]) - ranks[e] - ranks[e - 1] for e in ells}
res = {"box": box, "prime": p, "cartan_counts": cart, "dims": {e: len(bases[e]) for e in need},
       "Q0_ranks": ranks, "H": H, "2JL": {e: sum(box) - e for e in ells}, "seconds": round(time.time() - t0, 1)}
print(json.dumps(res))
tag = "_".join(map(str, box))
Path(__file__).with_name("s2_H_%s_l%s_p%d.json" % (tag, "-".join(map(str, ells)), p)).write_text(json.dumps(res, indent=1))
