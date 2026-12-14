"""Corollary cor:spkernel on the atlas: every stored kernel value of a 2-connected series-parallel graph lies in
Q (T=0) or Q pi^{k(G)} (T=1), k(G) from the recursion of Definition def:spindex.
Run from the repo root: python3 subject/foundations/checks/sp_kernels.py
"""
import json
import sys
from fractions import Fraction as Fr


def sp_index(nv, edges):
    """(k, h) of a 2-connected series-parallel multigraph, or None."""
    E = [(min(u, v), max(u, v), 0, 0) for u, v in edges]
    while len(E) > 1:
        done = False
        for i in range(len(E)):
            for j in range(i + 1, len(E)):
                if E[i][:2] == E[j][:2]:
                    k1, h1, k2, h2 = E[i][2], E[i][3], E[j][2], E[j][3]
                    new = (E[i][0], E[i][1], k1 + k2 + (h1 % 2 == 0 and h2 % 2 == 0), h1 + h2 + 1)
                    E = [e for t, e in enumerate(E) if t not in (i, j)] + [new]
                    done = True
                    break
            if done:
                break
        if done:
            continue
        deg = {}
        for u, v, _, _ in E:
            deg[u] = deg.get(u, 0) + 1
            deg[v] = deg.get(v, 0) + 1
        mids = [w for w, d in deg.items() if d == 2]
        if not mids:
            return None
        w = mids[0]
        i, j = [t for t, e in enumerate(E) if w in e[:2]]
        x = E[i][0] if E[i][1] == w else E[i][1]
        y = E[j][0] if E[j][1] == w else E[j][1]
        if x == y:
            return None
        k1, h1, k2, h2 = E[i][2], E[i][3], E[j][2], E[j][3]
        new = (min(x, y), max(x, y), k1 + k2 + (h1 % 2 == 1 and h2 % 2 == 1), h1 + h2)
        E = [e for t, e in enumerate(E) if t not in (i, j)] + [new]
    return E[0][2], E[0][3]


def channels(value):
    keys = set()
    for term in value:
        for key, c in term["coeff"].items():
            if Fr(c) != 0:
                keys.add(key)
    return keys


def main():
    vals = json.load(open("subject/atlas/values.json"))["values"]
    stats = {}
    bad = []
    for ent in vals:
        T = ent["T"]
        if T not in (0, 1) or not isinstance(ent.get("value"), list):
            continue
        g = ent["graph"]
        r = sp_index(g["nv"], g["edges"])
        if r is None:
            continue
        k, h = r
        keys = channels(ent["value"])
        want = {"1"} if T == 0 else {"pi^%d" % k}
        ok = keys <= want
        s = stats.setdefault((T, k if T == 1 else 0), [0, 0, 0])
        s[0] += ok
        s[1] += 1
        s[2] += not keys
        if not ok:
            bad.append((ent["vid"], ent["id"], T, k, sorted(keys)))
    for (T, k), (a, b, z) in sorted(stats.items()):
        print("T=%d k=%d: %d/%d entries in %s (zero: %d)" % (T, k, a, b, "Q" if T == 0 else "Q pi^%d" % k, z))
    for b in bad:
        print("MISMATCH", b)
    print("corollary %s" % ("PASS" if not bad else "FAIL"))
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
