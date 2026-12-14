"""Independent rooted reconstruction and simultaneous first-rank tests for W5."""

from collections import Counter
from importlib import import_module
import json
from flint import fmpq as Q, fmpq_mat as M, fmpz_mat as Z

w = import_module("2026-12-13-w4-support")
HERE, FIRST = w.HERE, w.FIRST


def inputs():
    D = w.read(w.HIST / "enum_d3.json")["twistor"]
    legends = w.read(FIRST.parent / "kernels.json")
    choices = []
    zero = []
    witnesses = {
        r["index"]: r
        for r in map(
            json.loads,
            (w.HIST / "source_rank/density_certificates.jsonl")
            .read_bytes()
            .splitlines(),
        )
        if r["family"] == "twistor"
    }
    for i, r in enumerate(D["tree"] + D["unicyclic"]):
        if r["core"] != "W5":
            continue
        v = legends[i]
        E, S = w.original(i, r)
        assert i == v["index"] and v["classification"] == r["cls"]
        assert (E, S) == (v["original_edges"], v["full_balanced_sources"])
        D, C, G = w.chart(E, S, witnesses[i])
        if witnesses[i]["density_status"] == "zero":
            assert not any(map(Q, v["channels"].values()))
            zero.append(i)
        else:
            choices.append((i, int(r["cls"][1]), C, G))
    assert zero == [487, 535, 553]
    assert Counter(d for i, d, C, G in choices) == {1: 3, 2: 53, 3: 61}
    return choices, zero, legends


def top(charts):
    first, proof = w.required(charts, 6, "first")
    small, low = w.required(charts, 8, "rational")
    padded, pad = w.required(charts, 9, "closed")
    nests = [(a, b) for a in first for b in padded if set(a) <= set(b)]
    return (
        first,
        small,
        padded,
        dict(
            first=proof,
            eight=low,
            nine=pad,
            nests=dict(count=len(nests), first=nests[:1], digest=w.digest(nests)),
        ),
    )


def direct(g, S, D, d):
    K = list(map(Q, g["bare"]))
    assert K[0] and len(K) == 4
    Y = [[[Q(z) for z in v] for v in e] for e in g["all_currents"]]
    assert len(Y) == 16 and all(len(e) == 3 for e in Y)
    assert M(D) * M([sum(e, []) for e in Y]) == M(
        [[z * x for z in row for x in K] for row in S[:-1]]
    )
    intervals = [(1, 1), w.bounds(3), w.bounds(5), w.bounds(7)]
    vals = []
    for e in Y:
        for v in e:
            assert not any(v[d + 1 :])
            a, b = [
                sum(op(x * z for z in t) for x, t in zip(v, intervals))
                for op in (min, max)
            ]
            assert a * b > 0 or not any(v)
            vals.append(1 if a > 0 else -1 if b < 0 else 0)
    return vals


def cycle(g, S):
    # For the exceptional eight-set restrict to a basis of four
    # quotient rows and solve for a missing functional first.
    real = import_module("2026-12-13-w4-real")
    K = list(map(Q, g["bare"]))
    Y = [[[Q(z) for z in v] for v in e] for e in g["all_currents"]]
    X = [[[K[0] * v[j] - v[0] * K[j] for j in range(1, 4)] for v in e] for e in Y]
    I = []
    for j in S:
        if M([sum(X[l], []) for l in I + [j]]).rank() > len(I):
            I.append(j)
    assert len(I) == 4
    f = real.resultant({"all_currents": X}, I)
    return (
        dict(
            index=g["index"],
            basis=I,
            real=real.sturm(f),
            primes=real.galois(f),
            digest=w.digest(str(f)),
        ),
        f.discriminant(),
    )


def evaluate(i, d, g, legends, first, special, padded, lowrank):
    r = legends[i]
    D = Z(
        [[int(a == j) - int(b == j) for a, b in r["original_edges"]] for j in range(11)]
    )
    assert g["weights"] == [0, 3, 5, 7] and g["bare"] == [
        r["channels"][k] for k in ("0", "3", "5", "7")
    ]
    signs = direct(g, r["full_balanced_sources"], D, d)
    w.test(g, d, False, first)
    w.test(g, d, True, padded)
    if lowrank:
        proof = cycle(g, special)
    else:
        w.test(g, d, True, [special])
        proof = None
    return signs, proof


def real_nines(charts, data):
    from itertools import combinations

    sets = list(combinations(range(16), 9))
    for i, d, C, G in sorted(charts, key=lambda t: -t[1]):
        sets = [
            t
            for t in sets
            if (r := Z([C[j] for j in t]).rank()) >= (3 if d == 1 else 4)
            and Z([G[j] for j in t]).rank() == r + 3
        ]
    initial = len(sets)
    tests = []
    for i, d, C, G in charts:
        if d != 3:
            continue
        survive = []
        for t in sets:
            if Z([C[j] for j in t]).rank() == 4:
                a, _ = cycle(data[i], t)
                tests.append((i, t, a["real"], a["digest"]))
                if a["real"]:
                    continue
            survive.append(t)
        sets = survive
    for i, d, C, G in charts:
        full = [t for t in sets if d != 3 or Z([C[j] for j in t]).rank() == 5]
        w.test(data[i], d, True, full)
    return sets, dict(
        initial=initial,
        tests=len(tests),
        digest=w.digest(tests),
        count=len(sets),
        accepted=w.digest(sets),
    )


def verify(charts, zero, legends, data):
    first, small, pad, result = top(charts)
    assert first == [(3, 4, 6, 7, 14, 15)]
    assert small == [(1, 5, 8, 9, 11, 13, 14, 15)]
    assert len(pad) == 312
    S = small[0]
    discs = []
    fields = []
    total = Counter()
    signs = []
    for i, d, C, G in charts:
        rank = Z([C[j] for j in S]).rank()
        g = data[i]
        vs, p = evaluate(i, d, g, legends, first, S, pad, rank < d + 2)
        signs.append((i, vs))
        total[d, "positive"] += vs.count(1)
        total[d, "negative"] += vs.count(-1)
        total[d, "zero"] += vs.count(0)
        total[d, "terms"] += g["terms"]
        total[d, "histograms"] += g["report"]["histograms"]
        if p:
            assert d == 3 and rank == 4
            fields.append(p[0])
            discs.append(p[1])
    assert len(fields) == 16 and any(r["real"] for r in fields)
    primes = import_module("2026-12-13-w4-real").split(discs)
    real, counts = real_nines(charts, data)
    assert set(pad) <= set(real)
    counts["extra"] = sorted(set(real) - set(pad))
    return dict(
        zero=zero,
        signs=w.digest(signs),
        totals={
            d: {k: v for (i, k), v in total.items() if i == d} for d in range(1, 4)
        },
        **result,
        sextic=fields,
        legendre=primes,
        over_real=counts,
    )


def main():
    charts, zero, legends = inputs()
    records = {}
    hist = {}
    for tag, name in (
        ("wheels", "wheels"),
        ("r35", "prior"),
        ("r25", "wheel_r25"),
        ("r35-rest", "wheel_r35"),
    ):
        for v in w.read(FIRST / (name + ".json")):
            i = v["index"]
            if legends[i]["core"] == "W5":
                assert i not in records
                records[i] = v
        for v in map(
            json.loads,
            (HERE / f"2026-12-13-twistor-{tag}.jsonl").read_bytes().splitlines(),
        ):
            i = v["index"]
            if legends[i]["core"] == "W5":
                assert i not in hist
                hist[i] = v
    assert set(records) == set(hist) == {i for i, d, C, G in charts}
    solves = Counter()
    for i, d, C, G in charts:
        g = records[i]
        h = hist[i]
        assert h["bare"] == g["bare"] and h["current_sha256"] == w.digest(
            g["all_currents"]
        )
        assert (
            g["cotrees"] == h["cotrees"]
            and g["report"]["histograms"] == h["histograms"]
        )
        solves[d] += sum(p["nodes"] for p in h["geometry"])
    return dict(solves=dict(solves), **verify(charts, zero, legends, records))


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
