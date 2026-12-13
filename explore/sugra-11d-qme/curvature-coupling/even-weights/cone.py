"""Integer checks for the translation and punctured-cone arguments."""
from collections import Counter
from itertools import combinations
from json import dumps
from math import comb


def pfaffians():
    # Five coordinates of *(F wedge F)/2, in the standard volume frame.
    indices = "12345"
    weights = dict(zip(("".join(p) for p in combinations(indices, 2)),
                       (1, 0, 0, 1, 0, 2, 2, 2, 0, 0)))
    pf, leads = {}, {}
    for j, omit in enumerate(indices):
        a, b, c, d = indices.replace(omit, "")
        pf[omit] = {(a+b, c+d): (-1)**j, (a+c, b+d): -(-1)**j,
                    (a+d, b+c): (-1)**j}
        if j >= 2:
            options = sorted((weights[p]+weights[q], p, q) for p, q in pf[omit])
            assert options[-1][0] > options[-2][0]
            leads[omit] = options[-1][1:]
    assert len(set(sum(leads.values(), ()))) == 6
    for a in indices:
        row = Counter()
        for b in indices.replace(a, ""):
            label = min(a, b)+max(a, b)
            for mon, coefficient in pf[b].items():
                row[tuple(sorted((label,)+mon))] += (1 if a < b else -1)*coefficient
        assert not any(row.values())
    return leads


def hilbert():
    # Dimensions of the coefficient duals used by the support complex.
    def sym(d):
        return comb(d+9, 9) if d >= 0 else 0
    values = []
    for b in range(11):
        h = sym(b)-5*sym(b-2)+5*sym(b-3)-sym(b-5)
        assert h == comb(b+4, 4)**2-comb(b+5, 4)*comb(b+3, 4)
        values.append(h)
    return values


def planar():
    # Expand exterior-power characters, retaining Taylor profiles.
    pol = Counter({((), 0): 1})
    for j in range(2, 8):
        for a in range(j+2):
            add = Counter()
            for (profile, h), m in pol.items():
                if sum(profile)-len(profile)+j-1 <= 6:
                    add[(profile+(j,), h+2*a-j-1)] += m
            pol.update(add)
    table = {}
    for profile, h in sorted(pol):
        if h or sum(profile)-len(profile) != 6:
            continue
        lo, hi = pol[profile, 0], pol[profile, 2]
        assert lo >= hi
        table["".join(map(str, profile))] = [lo, hi, lo-hi]
    assert {p: t[-1] for p, t in table.items() if t[-1]} == {"44": 1, "234": 1}

    # Check the integral alternating form on quintics by both raising
    # and lowering. Powers a index p^a q^(5-a).
    def pair(a, b):
        return (-1)**(5-a)*(10//comb(5, a)) if a+b == 5 and 0 <= a <= 5 else 0
    for a in range(6):
        for b in range(6):
            assert pair(a, b)+pair(b, a) == 0
            assert (5-a)*pair(a+1, b)+(5-b)*pair(a, b+1) == 0
            assert a*pair(a-1, b)+b*pair(a, b-1) == 0
    inputs = [(3, 0), (3, 1), (0, 5)]
    value = 0
    for i in range(3):
        (a, b), (c, d), (e, f) = inputs[i:]+inputs[:i]
        if a+b+c+d == 7 and e+f == 5:
            value += (a*d-b*c)*pair(a+c-1, e)
    assert value == 30
    return table, value


if __name__ == "__main__":
    profiles, bracket = planar()
    print(dumps({"leading_pairs": pfaffians(), "support_coefficients": hilbert(),
                 "planar_weights_0_2_and_invariants": profiles,
                 "integer_pairing_of_bracket": bracket}, indent=2))
