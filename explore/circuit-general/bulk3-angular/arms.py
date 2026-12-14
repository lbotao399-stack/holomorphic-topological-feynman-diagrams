"""Triangle arms with one side spoke and an additional triangle subdivision."""

from math import comb
from flint import fmpz
from v7_spokes import (
    DATA,
    HERE,
    M,
    row,
    nx,
    Counter,
    cache,
    json,
    combinations,
    nullspace,
)
from pair_path import components
from pair_orbits import full, prime


def geometry(i):
    data = DATA[i]
    assert data["core"] == "V8_1"
    G = nx.Graph(data["edges"])
    nx.set_edge_attributes(G, 0, "k")
    assert set(data["S0"]) == set(range(8, 12))
    for v in range(8, 12):
        a, b = G[v]
        assert a != b and not G.has_edge(a, b)
        G.add_edge(a, b, k=G[v][a]["k"] + G[v][b]["k"] + 1)
        G.remove_node(v)
    T, U = [set(t) for t in nx.enumerate_all_cliques(G) if len(t) == 3]
    assert not T & U
    (join,) = ({a, b} for a in T for b in U if b in G[a])
    inside = T | U
    result = {}
    for a, b, k in G.edges(data="k"):
        if not k:
            continue
        edge = {a, b}
        if edge <= T or edge <= U:
            if k == 2 and edge & join:
                name = "double"
            elif k == 1:
                name = "single"
            else:
                return
        elif len(edge & inside) == 1 and k == 1:
            name = "spoke"
        else:
            return
        if name in result:
            return
        result[name] = sorted(edge)
    if len(result) == 3:
        return result


indices = tuple(i for i, d in enumerate(DATA) if d["core"] == "V8_1" and geometry(i))


@cache
def read(i):
    if i in (78, 132, 153):
        d = json.loads((HERE.parent / f"bulk3-star/graph_{i:03d}.json").read_bytes())
        K, Y = d["bare_coefficient"], d["first_current_coefficients"]
    else:
        d = json.loads((HERE / f"current_{i}.json").read_bytes())
        K, Y = d["bare"], d["currents"]
    K = row(K)
    Y = [[row(v) for v in e] for e in Y]
    assert len(Y) == 16 and all(len(e) == 3 for e in Y) and K[0]
    A = M([sum(e, []) for e in Y])
    B = M([[int(u == j) - int(v == j) for u, v in DATA[i]["edges"]] for j in range(12)])
    assert (B * A).tolist() == [
        [(int(j == k) - int(j == 11)) * x for k in range(8, 11) for x in K]
        for j in range(12)
    ]
    return K, Y, [A.rank(), M(sum(Y, [])).rank()]


def classes(k):
    out = {}
    for S in combinations(range(16), k):
        g = tuple(i for i in indices if components(i, S))
        if g:
            out[S] = g
    return out


def active_test(S, g):
    N = nullspace([read(i)[0] for i in g])
    d = len(N)
    assert d == max(0, 5 - len(g))
    if d == 0:
        return 0
    assert d in (1, 2)
    U = [[(M(read(i)[1][j]) * M(N).transpose()).tolist() for j in S] for i in g]
    return full(U, 3 if d == 1 else 5)


def census(k):
    G = classes(k)
    counts = Counter(map(len, G.values()))
    counts[0] = comb(16, k) - len(G)
    return dict(sorted(counts.items())), G


def run():
    assert len(DATA) == 410 and sum(d["core"] == "V8_1" for d in DATA) == 136
    assert indices == (78, 81, 87, 90, 132, 135, 151, 152, 153, 154, 157, 169)
    assert fmpz(prime).is_prime()
    graphs = {i: dict(marks=geometry(i), ranks=read(i)[2]) for i in indices}
    fail = []
    degrees = Counter()
    raised = []
    for S in combinations(range(16), 3):
        U = [[read(i)[1][j] for j in S] for i in indices]
        count = sum(M([sum(e, []) for e in b]).rank() == 3 for b in U)
        if count <= 4:
            fail.append([S, count])
            continue
        if S == (5, 11, 12):
            assert full(U, 6) == 210
            degrees[6] += 1
            raised.append(S)
        else:
            assert full(U, 5) == 126
            degrees[5] += 1
    assert len(fail) == 6 and degrees == {5: 553, 6: 1}
    counts5, G5 = census(5)
    counts6, G6 = census(6)
    assert max(counts5) == 4 and counts6[2] == 101
    successes = [[S, g, active_test(S, g)] for S, g in G6.items() if len(g) >= 3]
    assert len(successes) == 62
    return dict(
        graphs=graphs,
        prime=prime,
        failures=fail,
        degree_counts=degrees,
        sextic=raised,
        five=counts5,
        six=counts6,
        active_successes=successes,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
