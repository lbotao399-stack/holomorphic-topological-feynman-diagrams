"""Unrooted cubic cores and their projective column bounds."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from fractions import Fraction

vertices = tuple(range(6))
perms = tuple(permutations(vertices))


def components(edges):
    c = list(vertices)
    for a, b in edges:
        i, j = c[a], c[b]
        c = [i if x == j else x for x in c]
    return len(set(c))


def send(edges, p):
    return tuple(tuple(sorted((p[a], p[b]))) for a, b in edges)


def regular(free, edges=()):
    if not free:
        yield edges
        return
    i = free[0]
    n = free.count(i)
    for js in combinations_with_replacement(sorted(set(free) - {i}), n):
        rest = list(free[n:])
        if any(js.count(j) > rest.count(j) for j in set(js)):
            continue
        for j in js:
            rest.remove(j)
        yield from regular(tuple(rest), edges + tuple((i, j) for j in js))


def cores():
    seen = set()
    for e in regular(tuple(i for i in vertices for _ in range(3))):
        if e in seen or any(components(e[:i]+e[i+1:]) != 1 for i in range(9)):
            continue
        orbit = {tuple(sorted(send(e, p))) for p in perms}
        seen.update(orbit)
        yield min(orbit)


def automorphisms(e):
    for p in perms:
        f = send(e, p)
        if tuple(sorted(f)) != e:
            continue
        opts = [tuple(permutations(i for i, v in enumerate(e) if v == x))
                for x in sorted(set(e))]
        for dests in product(*opts):
            perm = [None]*len(e)
            for x, dest in zip(sorted(set(e)), dests):
                for i,j in zip((k for k,v in enumerate(f) if v == x), dest):
                    perm[i] = j
            yield tuple(perm)


def flats(e):
    ranks = {s: len(s)+1-components(x for i,x in enumerate(e) if i not in s)
             for d in range(1,10) for s in combinations(range(9),d)}
    return sorted((r,s) for s,r in ranks.items() if r < 4 and not any(
        ranks[tuple(sorted(s+(i,)))] == r for i in range(9) if i not in s))


def allowed(e):
    closing = [[] for _ in e]
    for rank, subset in flats(e):
        closing[max(subset)].append((6*rank,subset[:-1]))
    def extend(lengths, left):
        m = 9-len(lengths)
        if not m:
            if not left:
                yield lengths
            return
        upper = min([6,left-(m-1)] + [lim-sum(lengths[i] for i in s)
                                      for lim,s in closing[len(lengths)]])
        for ell in range(max(1,left-6*(m-1)), upper+1):
            yield from extend(lengths+(ell,), left-ell)
    return extend((),25)


def classify(e):
    group = list(automorphisms(e))
    assert len(set(group)) == len(group)
    hist = Counter()
    seen = set()
    count = 0
    for lengths in allowed(e):
        count += 1
        if lengths in seen:
            continue
        orbit = {tuple(lengths[i] for i in p) for p in group}
        assert not seen.intersection(orbit)
        seen.update(orbit)
        hist[len(group)//len(orbit)] += 1
    mass = sum(Fraction(n,a) for a,n in hist.items())
    assert mass == Fraction(count,len(group)) and count == len(seen)
    return len(group),count,sum(hist.values()),mass,dict(sorted(hist.items()))


if __name__ == '__main__':
    total = Counter()
    rows = list(cores())
    print('cores',len(rows))
    for e in rows:
        g,raw,orbits,mass,hist = classify(e)
        print(' '.join(str(a)+str(b) for a,b in e), g,raw,orbits,mass,hist,flush=True)
        total.update({'assignments':raw,'orbits':orbits,'mass':mass})
    print(dict(total))
