"""SL(3)_theta x SL(2)_z: (i) [Q_0, E] = 0 on SU(2) cochains; (ii) [Q_1, E] = 0 on derivative-free cochains
(theta part); (iii) O_0 is annihilated by all off-diagonal E_ij of gl(3) (SL(3) singlet) and by sl(2)_z."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import su2lib as S  # noqa: E402
sys.path.insert(0, str(S.ROOT / "explore/twisted-holography-N4/finiteN_k2/threshold"))
import boundary as B  # noqa: E402

out = {}
ops = {("theta", i, j): S.letter_action("theta", i, j) for i in (1, 2, 3) for j in (1, 2, 3) if i != j}
ops.update({("z", i, j): S.letter_action("z", i, j) for i, j in ((0, 1), (1, 0))})

# (i),(ii) on sector (2,2,2;0,0)/(1,1) and (2,2,1;1,0)
cnt = {"Q0": 0, "Q1": 0}
for sector in [(2, 2, 2, 1, 1), (2, 2, 1, 1, 0), (1, 1, 1, 1, 1)]:
    bx = S.Box(tuple(x + 1 for x in sector[:3]) + (sector[3] + 1, sector[4] + 1))
    for ell in range(2, 8):
        b, _ = S.invariant_basis(S.Box(sector), ell)
        for ws, _v in b:
            v = bx.product(ws)
            for name, act in ops.items():
                r = {}
                bx.add(r, S.Q0_poly(bx, S.apply_derivation(bx, v, act)))
                bx.add(r, S.apply_derivation(bx, S.Q0_poly(bx, v), act), -1)
                assert not r, ("Q0", sector, ell, name)
                cnt["Q0"] += 1
                if sector[3:] == (0, 0) or name[0] == "theta":
                    pass
            if sector[3:] == (1, 1):
                pass
out["Q0_commutes"] = cnt["Q0"]
# (ii) Q1 (derivative-free inputs) vs theta-generators on derivative-free cochains
for sector in [(2, 2, 2, 0, 0), (3, 2, 2, 0, 0), (3, 3, 3, 0, 0)]:
    bx = S.Box(sector[:3] + (1, 1))
    for ell in range(2, 10):
        b, _ = S.invariant_basis(S.Box(sector), ell)
        for ws, _v in b:
            v = bx.product(ws)
            for name, act in ops.items():
                if name[0] != "theta":
                    continue
                r = {}
                bx.add(r, S.Q1(bx, S.apply_derivation(bx, v, act)))
                bx.add(r, S.apply_derivation(bx, S.Q1(bx, v), act), -1)
                assert not r, ("Q1", sector, ell, name)
                cnt["Q1"] += 1
out["Q1_commutes_theta"] = cnt["Q1"]
# (iii) O_0
bx = S.Box((4, 4, 4, 1, 1))
O0 = {}
for c, words in B.threshold_words():
    bx.add(O0, bx.product(words), c)
assert O0 and not S.Q0_poly(bx, O0)
out["O0_terms"] = len(O0)
out["O0_annihilated_by"] = {}
for name, act in ops.items():
    out["O0_annihilated_by"][str(name)] = not S.apply_derivation(bx, O0, act)
print(json.dumps(out, indent=1))
Path(__file__).with_suffix(".json").write_text(json.dumps(out, indent=1))
