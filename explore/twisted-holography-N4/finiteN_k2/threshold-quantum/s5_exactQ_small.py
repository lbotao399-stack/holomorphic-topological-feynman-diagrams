"""Exact rational H(Q_0) (fraction-free elimination, rank_mod.SpanQ) in the small d_4-target sectors
(0,0,0;4,4) and (0,0,0;5,3) at l = 4, and (4,4,4;0,0) at l = 7; SL(2)_z-singlet multiplicity
= dim H_(4,4) - dim H_(5,3)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import su2lib as S  # noqa: E402
from holography import rank_mod  # noqa: E402

out = {}
for box, ell in [((0, 0, 0, 4, 4), 4), ((0, 0, 0, 5, 3), 4), ((4, 4, 4, 0, 0), 7), ((5, 4, 3, 0, 0), 7)]:
    bx = S.Box(box)
    ranks = {}
    dims = {}
    for l in (ell - 1, ell):
        b, _ = S.invariant_basis(bx, l)
        dims[l] = len(b)
        sp = rank_mod.SpanQ()
        for ws, v in b:
            sp.add(bx.Q0(ws))
        ranks[l] = sp.dim()
    # independence of the basis over Q at l
    spb = rank_mod.SpanQ()
    for ws, v in S.invariant_basis(bx, ell)[0]:
        spb.add(v)
    assert spb.dim() == dims[ell]
    H = dims[ell] - ranks[ell] - ranks[ell - 1]
    out[str(box)] = {"l": ell, "dim": dims, "rank_Q": ranks, "H_Q": H}
    print(box, out[str(box)], flush=True)
out["SL2_singlets_(0,0,0;4,4)_4"] = out[str((0, 0, 0, 4, 4))]["H_Q"] - out[str((0, 0, 0, 5, 3))]["H_Q"]
print(json.dumps(out))
Path(__file__).with_suffix(".json").write_text(json.dumps(out, indent=1))
