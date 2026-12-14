"""Corollary cor:spkernel on the atlas: every stored kernel value of a 2-connected series-parallel graph lies in
Q (T=0) or Q pi^{k(G)} (T=1), k(G) from the recursion of Definition def:spindex.
Corollary cor:lowloop: every atlas value with n <= 3 lies in the field of eq:lowloop.
Corollary cor:fourloop: every atlas value with n = 4, T = 0 lies in the field of its series-parallel core.
Files: subject/atlas/values.json, subject/atlas/values_computed.json.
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
    if isinstance(value, dict):
        return {key for key, c in value.items() if Fr(c) != 0}
    keys = set()
    for term in value:
        for key, c in term["coeff"].items():
            if Fr(c) != 0:
                keys.add(key)
    return keys


def entries():
    for f in ("values.json", "values_computed.json"):
        for ent in json.load(open("subject/atlas/" + f))["values"]:
            if isinstance(ent.get("value"), (list, dict)) and ent["T"] in (0, 1):
                yield f, ent


def lowloop(loops):
    """eq:lowloop: n<=3; returns list of mismatches."""
    stats, bad = {}, []
    for f, ent in entries():
        n = loops.get(ent["id"])
        if n is None or n > 3:
            continue
        g = ent["graph"]
        sp = sp_index(g["nv"], g["edges"]) is not None
        T = ent["T"]
        if T == 1:
            want = {"pi^1"} if n == 2 else set()
        else:
            want = {"1"} if (sp or n < 3) else {"1", "z3"}
        keys = channels(ent["value"])
        ok = keys <= want
        s = stats.setdefault((n, T, sp), [0, 0])
        s[0] += ok
        s[1] += 1
        if not ok:
            bad.append((f, ent["vid"], ent["id"], n, T, sp, sorted(keys)))
    tot = [0, 0]
    for (n, T, sp), (a, b) in sorted(stats.items()):
        print("lowloop n=%d T=%d %s: %d/%d" % (n, T, "SP" if sp else "K4", a, b))
        tot[0] += a
        tot[1] += b
    print("lowloop total: %d/%d" % tuple(tot))
    return bad


def core(edges):
    """Series and parallel moves to a bigon or a simple graph of minimum degree >= 3; name of the result."""
    import networkx as nx
    E = [tuple(sorted(e)) for e in edges]
    changed = True
    while changed and len(E) > 2:
        changed = False
        seen = set()
        for i, e in enumerate(E):
            if e in seen:
                E.pop(i)
                changed = True
                break
            seen.add(e)
        if changed:
            continue
        deg = {}
        for u, v in E:
            deg[u] = deg.get(u, 0) + 1
            deg[v] = deg.get(v, 0) + 1
        for w, d in deg.items():
            if d == 2:
                inc = [e for e in E if w in e]
                x = inc[0][0] if inc[0][1] == w else inc[0][1]
                y = inc[1][0] if inc[1][1] == w else inc[1][1]
                if x == y:
                    continue
                E = [e for e in E if w not in e] + [tuple(sorted((x, y)))]
                changed = True
                break
    if len(E) <= 2:
        return "bigon"
    g = nx.Graph(E)
    for name, h in [("K4", nx.complete_graph(4)), ("W4", nx.wheel_graph(5)),
                    ("prism", nx.circular_ladder_graph(3)), ("K33", nx.complete_bipartite_graph(3, 3))]:
        if g.number_of_edges() == h.number_of_edges() and nx.is_isomorphic(g, h):
            return name
    return "other"


FIELD4 = {"bigon": {"1"}, "K4": {"1", "z3"}, "W4": {"1", "z3", "z5"}, "prism": {"1", "z3", "z5"},
          "K33": {"1", "z3", "z5"}}


def fourloop(loops):
    stats, bad = {}, []
    for f, ent in entries():
        if loops.get(ent["id"]) != 4 or ent["T"] != 0:
            continue
        c = core(ent["graph"]["edges"])
        keys = channels(ent["value"])
        ok = c in FIELD4 and keys <= FIELD4[c]
        s = stats.setdefault(c, [0, 0])
        s[0] += ok
        s[1] += 1
        if not ok:
            bad.append((f, ent["vid"], ent["id"], c, sorted(keys)))
    tot = [0, 0]
    for c, (a, b) in sorted(stats.items()):
        print("fourloop T=0 core %s: %d/%d" % (c, a, b))
        tot[0] += a
        tot[1] += b
    print("fourloop total: %d/%d" % tuple(tot))
    return bad


def main():
    loops = {x["id"]: x["n"] for x in json.load(open("subject/atlas/graphs.json"))["graphs"]}
    stats = {}
    bad = []
    for f, ent in entries():
        T = ent["T"]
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
    print("corollary cor:spkernel %s" % ("PASS" if not bad else "FAIL"))
    bad2 = lowloop(loops)
    for b in bad2:
        print("MISMATCH", b)
    print("corollary cor:lowloop %s" % ("PASS" if not bad2 else "FAIL"))
    bad3 = fourloop(loops)
    for b in bad3:
        print("MISMATCH", b)
    print("corollary cor:fourloop %s" % ("PASS" if not bad3 else "FAIL"))
    bad = bad + bad2 + bad3
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
