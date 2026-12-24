"""Exact composition, homotopy and old-current checks for eight vectors."""

from collections import Counter, defaultdict
from itertools import product


def coefficients(expr, rules):
    """Expand a sum of signed noncommuting words, using the indicated identities."""
    todo = [
        (word.lstrip("-"), -1 if word.startswith("-") else 1) for word in expr.split()
    ]
    result = Counter()
    while todo:
        word, sign = todo.pop()
        for source, target in rules.items():
            if source not in word:
                continue
            left, right = word.split(source, 1)
            for term in target.split():
                multiplier = -1 if term.startswith("-") else 1
                todo.append((left + term.lstrip("-") + right, sign * multiplier))
            break
        else:
            result[word] += sign
    return sorted((w, c) for w, c in result.items() if c)


def check(expr, expected, rules):
    lhs = coefficients(expr, rules)
    rhs = coefficients(expected, rules)
    assert lhs == rhs, (expr, lhs, rhs)
    return lhs


def homotopy():
    # s and d are point gauges, x is transport. j,y,z are J0,J1,Z0.
    # v,t stand for E7,D7. u is the primitive of v-jt. g denotes G1.
    rules = {"sx": "-xs", "sy": "g -xj jx", "su": "v -jt"}
    check("sY -sxu -syt", "sY xv -gt -jxt", rules)
    # a,b denote B1,B0. Terms dB1 and dZ1 vanish by degree.
    rules = {"xb": "-bx -as", "xz": "zx aj by", "su": "v -jt"}
    projected = check("xR -xbu xzt", "xR av bxu byt zxt", rules)
    assert coefficients("xR -xbu xzt -xR -av -bxu -zxt", rules) == [("byt", 1)]
    print("one-vector projection", projected)


def point_maps():
    # d,s,k,n denote the pure, two-, four- and six-spinor differentials.
    # U is the pure theta, L the first derivative with two spinors on
    # both sides, p the shifted bracket, A the shifted lowering tree.
    rules = {
        "dd": "",
        "ss": "",
        "kk": "",
        "nn": "",
        "db": "-bs",
        "sg": "-gk",
        "bg": "",
        "gh": "",
        "kp": "-ps",
        "kh": "-hn",
        "dU": "-Us -rb -bL",
        "sL": "-Ls -cb -gp",
    }
    for component in ("ddR dbE bsE -bgD", "ssE -sgD -gkD", "kkD"):
        check(component, "", rules)
    paired = [
        check("dUg bLg bgA", "Ugk", rules),
        check("sLg sgA gpg gkA gAk", "Lgk gAk", rules),
        check("-kpg -kkA -kAk", "-pgk -kAk -Akk", rules),
    ]
    high = {"bL": "-dU -Us -rb", "Ux": "", "Usx": "", "bx": "", **rules}
    check("-bLx", "", high)
    check("-sLx -gpx", "Lsx", high)
    check("kpx", "-psx", high)
    check("-gh", "", rules)
    check("kh", "-hn", rules)
    print("paired chain map", paired)


def derivative_signs():
    # X,Y,K = J0,J2,K0. m,n and i,j are the first and second
    # ordinary pure and two-spinor derivatives of H, V the third pure.
    # h is the ordinary four-spinor derivative, e the full tenth error.
    rules = {
        "dr": "-rd -bc",
        "du": "-ud -rr -bt -Uc",
        "dU": "-Us -rb -bL",
        "dV": "-ri -bj -um -Un",
        "dK": "-rX -bY -i",
        "dX": "-m",
        "sY": "e -cX -n",
        "sc": "-cd",
        "st": "-td -Lc -cr",
        "sL": "-Ls -cb -gp",
        "sj": "-ci -tm -Ln -gh -w",
    }
    pure = check("drK duX dUY dV bcK btX bLY bj", "-Ue", rules)
    spin = check("scK stX sLY sj", "-Le -gpY -gh -w", rules)
    # H = corrected four-spinor source from the first derivative alone.
    # RZ is the six-to-four term and r the discrepancy on six spinors.
    # Q denotes the complete shifted pair (P X9,Y_J(Z9)).
    rules = {
        "kp": "-ps",
        "sY": "e -cX -n",
        "pc": "",
        "kH": "-pn -RM -AQ",
        "kRZ": "RM -Rr",
        "kA": "D -Ak",
        "kJ": "xJ",
        "kC": "-Q -xJ",
        "DC": "",
    }
    last = check("-kpY -kH -kRZ -kAJ -kAC", "pe -DJ Rr", rules)
    print("ordinary sources", pure, spin, last)
    # J=Delta, C=C9*, g,G denote G0,G1. E and N are the eighth
    # and ninth ordinary errors. a is the two-spinor lowering tree.
    rules = {
        "E": "e -gJ",
        "N": "z -gC -GJ",
        "Ue": "",
        "az": "",
        "gA": "-ag",
    }
    output = [
        check("-UE", "UgJ", rules),
        check("-LE -aN gAC GAJ", "-Le LgJ aGJ GAJ", rules),
        check("pE -DJ Rr", "pe -pgJ -DJ Rr", rules),
    ]
    print("eighth triple", output)


def loss_bounds():
    # (h, old pairs, D slots replaced, fourth traces, allowed skew cuts)
    bounds = defaultdict(set)
    for s in (5, 4, 3):
        rows = [(6, 2, 0, 0, 0), (7, 1, 0, int(s == 3), 1), (7, 2, 1, int(s == 3), 0)]
        if s == 3:
            rows.append((6, 2, 0, 1, 0))
        if s != 4:
            rows.extend((8, k, k, 1 + int(s == 3), 2 - k) for k in range(3))
        for _, pairs, replaced, fourths, cuts in rows:
            assert cuts + pairs <= 2
            for d, c in product(range(cuts + 1), range(fourths + 1)):
                if d + c > cuts:
                    continue
                lost = replaced + d
                if s == 3:
                    assert fourths - c >= lost
                bounds[s, lost].add(2 * (s - lost) + 4 * (fourths - c))
    report = []
    for (s, lost), counts in sorted(bounds.items(), reverse=True):
        old = 2 * (s - lost) + 4 * lost * int(s == 3)
        assert old <= min(counts)
        local, contact = 22 - 8 - old, 26 - 8 - old
        assert local < 2 * 7 - 5 and contact <= 12
        report.append((s, lost, old, local, contact))
    assert len(report) == 8
    print("s, losses, old letters, local, contact", report)
    # Gauge increments on zero-vector operations. G and R cut two
    # spinors with five new skew actions. beta consumes one skew input.
    # The pure theta and first loop use the determinant arities.
    triple = (29 + 1 - 8, 27 + 1 - 2 - 8, 21 + 1 - 8)
    assert triple == (22, 18, 14)
    for q, loops in ((23 - 8, 0), (18 - 8, 1)):
        two = q + 5 * loops
        assert (two + 7, two + 3, two - 1) == triple
    assert (17 - 8) + 5 == triple[2]
    for gain in (12 - 10, 12 - 9):
        assert min(10 * (gain + v + u) for v, u in product(range(2), range(61))) > 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    homotopy()
    point_maps()
    derivative_signs()
    loss_bounds()
