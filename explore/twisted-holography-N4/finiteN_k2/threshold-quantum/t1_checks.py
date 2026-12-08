"""Checks of su2lib: (a) SU(2) basis dims and Q_0 ranks in (4,4,4;0,0) vs Prop. prop:bdry;
(b) Q_0 on traces == Q_0 derivation on components; (c) {Q_0,Q_1}=0 on derivative-free SU(2) cochains,
and failure of sign/antisymmetrization variants."""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import su2lib as S  # noqa: E402
from holography import rank_mod  # noqa: E402

t0 = time.time()
out = {}

# (a)
bx = S.Box((4, 4, 4, 0, 0))
dims, ranks = {}, {}
bases = {}
for ell in range(4, 13):
    b, _ = S.invariant_basis(bx, ell)
    bases[ell] = b
    dims[ell] = len(b)
for ell in range(4, 13):
    sp = rank_mod.SpanP(S.P1)
    for ws, v in bases[ell]:
        sp.add(bx.Q0(ws))
    ranks[ell] = sp.dim()
H = {l: dims[l] - ranks[l] - ranks.get(l - 1, 0) for l in dims}
out["444_dims"], out["444_Q0_ranks"], out["444_H"] = dims, ranks, H
assert [dims[l] for l in range(4, 13)] == [1, 6, 53, 153, 232, 226, 147, 54, 15]
assert [H[l] for l in range(4, 13)] == [0, 0, 1, 1, 4, 0, 4, 0, 1]
print("(a)", dims, ranks, H, round(time.time() - t0, 1), flush=True)

# (b) trace-level Q0 vs component derivation, on all l=7 basis elements
for ws, v in bases[7]:
    a = bx.Q0(ws)
    b = S.Q0_poly(bx, v)
    assert a == b
out["Q0_trace_vs_component_l7"] = len(bases[7])
print("(b) ok", round(time.time() - t0, 1), flush=True)

# (c) {Q0,Q1} on derivative-free cochains
def anticomm(bx, v, conv=S.sigma):
    a = S.Q0_poly(bx, S.Q1(bx, v, conv))
    b = S.Q1(bx, S.Q0_poly(bx, v), conv)
    r = {}
    bx.add(r, a)
    bx.add(r, b)
    return r


res = {}
for sector in [(1, 1, 1), (2, 1, 1), (2, 2, 1), (2, 2, 2), (3, 2, 2), (3, 3, 2), (3, 3, 3)]:
    big = S.Box(sector + (1, 1))
    small = S.Box(sector + (0, 0))
    tested = nonzero_q1 = 0
    variants = {"eps_only": lambda T: S.eps_sort(T, tuple(i for i in (1, 2, 3) if i not in T)),
                "parity_only": lambda T: S.sigma(T) * S.eps_sort(T, tuple(i for i in (1, 2, 3) if i not in T)),
                "flip_S2": lambda T: S.sigma(T) * (-1 if len(T) == 2 else 1)}
    fail_variant = {k: 0 for k in variants}
    for ell in range(2, 13):
        b, _ = S.invariant_basis(small, ell)
        if sector == (4, 4, 4) and ell not in (6, 7):
            continue
        for ws, _v in b:
            v = big.product(ws)
            q1 = S.Q1(big, v)
            if q1:
                nonzero_q1 += 1
            r = anticomm(big, v)
            assert not r, (sector, ell, ws)
            tested += 1
            for name, cv in variants.items():
                if anticomm(big, v, cv):
                    fail_variant[name] += 1
    res[str(sector)] = {"tested": tested, "Q1_nonzero": nonzero_q1, "variant_failures": fail_variant}
    print("(c)", sector, res[str(sector)], round(time.time() - t0, 1), flush=True)
out["anticommutator"] = res
out["seconds"] = round(time.time() - t0, 1)
Path(__file__).with_suffix(".json").write_text(json.dumps(out, indent=1))
