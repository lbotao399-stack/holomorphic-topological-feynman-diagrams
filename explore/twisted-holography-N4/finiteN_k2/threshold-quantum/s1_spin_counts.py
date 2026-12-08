"""(1) Input-spin bookkeeping for O_0; (2) SU(2)/U(2) cochain counts and Euler characteristics
in the Q-invariant charge class of O_0:  sectors (4-m,4-m,4-m;m,m), m=0..4 (Q_n: m -> m+n, l -> l+1-n).

Letter X_{a,b,S}: charge (1_S; a,b), parity 1+|S|, 2J_L = |S|+a+b-1.  Constant ghost (a,b,S)=(0,0,{}) excluded.
SU(2) invariant count = (Cartan weight 0) - (Cartan weight 1), adjoint weights -1,0,1.
U(2): one extra Cartan-weight-0 copy (centre).
"""
import json
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

ROOT = next(p for p in Path(__file__).resolve().parents if (p / ".htp-root").exists())
sys.path.insert(0, str(ROOT / "code"))
from holography import bg_words  # noqa: E402

sys.path.insert(0, str(ROOT / "explore/twisted-holography-N4/finiteN_k2/threshold"))


def twoJL(key):
    a, b, S = key
    return len(S) + a + b - 1


def spin_check():
    import boundary as B  # repository threshold module (letters, O_0 words)
    out = {}
    keys = B.KEYS
    words = list(B.threshold_words())
    contents = set()
    for c, ws in words:
        letters = [l for w in ws for l in w]
        contents.add(tuple(sorted(letters)))
        q = [0] * 5
        for l in letters:
            for i, v in enumerate(B.ALG.w[l]):
                q[i] += v
        jl = sum(twoJL(keys[l]) for l in letters)
        formula = sum(q) - len(letters)
        assert jl == formula == 5, (jl, formula)
        assert tuple(q) == (4, 4, 4, 0, 0)
    out["O0_letter_multisets"] = [[str(keys[l]) for l in m] for m in sorted(contents)]
    out["O0_2JL"] = 5
    # per-letter 2J_L (derivative-free letters)
    out["letter_2JL"] = {str(k): twoJL(k) for k in keys if k[0] == k[1] == 0}
    out["constant_ghost_2JL"] = -1
    # minimal contracted 2J_L of a Q_n fan: n+1 spokes, theta-degree 3n removed  -> 3n-(n+1)
    out["max_n_allowed_for_2JL5"] = max(n for n in range(1, 10) if 2 * n - 1 <= 5)
    # number of (b,beta) letters (LLC Thm b-00096: Q_n O = 0 for n > #(b,beta))
    out["num_b_beta"] = sorted({sum(1 for l in m if len(keys[l][2]) >= 2) for m in contents})
    return out


def letters_in(box):
    th = box[:3]
    out = []
    for r in range(4):
        for S in combinations((1, 2, 3), r):
            if any(th[i - 1] < 1 for i in S):
                continue
            for a in range(box[3] + 1):
                for b in range(box[4] + 1):
                    if not S and a == b == 0:
                        continue
                    out.append((a, b, S))
    return out


def weight(key):
    a, b, S = key
    return tuple(1 if i in S else 0 for i in (1, 2, 3)) + (a, b)


def counts(box, centre):
    """dict l -> dim of SU(2) (centre=False) or U(2) (centre=True) invariant cochains of charge box."""
    colours = (-1, 0, 0, 1) if centre else (-1, 0, 1)
    C = Counter({((0,) * 5, 0, 0): 1})
    for key in letters_in(box):
        w = weight(key)
        odd = (1 + len(key[2])) & 1
        for col in colours:
            new = Counter(C)
            for (q, l, h), c in C.items():
                n = 1
                while True:
                    if odd and n > 1:
                        break
                    q2 = tuple(x + n * y for x, y in zip(q, w))
                    if any(x > y for x, y in zip(q2, box)):
                        break
                    new[q2, l + n, h + n * col] += c
                    n += 1
            C = new
    res = {}
    for (q, l, h), c in C.items():
        if q == tuple(box) and h in (0, 1):
            res[l] = res.get(l, 0) + (c if h == 0 else -c)
    return {l: v for l, v in sorted(res.items()) if v}


def main():
    out = {"spin": spin_check()}
    sectors = {}
    for m in range(5):
        box = (4 - m, 4 - m, 4 - m, m, m)
        su = counts(box, False)
        u = counts(box, True)
        chi_su = sum((-1) ** (l + m) * v for l, v in su.items())
        chi_u = sum((-1) ** (l + m) * v for l, v in u.items())
        sectors[str(box)] = {
            "2JL_of_l": {l: 12 - m - l for l in su},
            "SU2_cochains": su,
            "U2_cochains": u,
            "chi_SU2_sign(-1)^(l+m)": chi_su,
            "chi_U2_sign(-1)^(l+m)": chi_u,
        }
        print(box, "SU2", su, "chi", chi_su)
        print(box, "U2 ", u, "chi", chi_u, flush=True)
    out["sectors"] = sectors
    out["index_SU2_Qinvariant_class"] = sum(s["chi_SU2_sign(-1)^(l+m)"] for s in sectors.values())
    out["index_U2_Qinvariant_class"] = sum(s["chi_U2_sign(-1)^(l+m)"] for s in sectors.values())
    print(json.dumps(out["spin"], indent=1))
    print("index SU2", out["index_SU2_Qinvariant_class"], "U2", out["index_U2_Qinvariant_class"])
    Path(__file__).with_suffix(".json").write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
