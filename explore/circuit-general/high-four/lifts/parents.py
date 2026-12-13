"""Admissible predecessor search by removing one bivalent vertex on each cotree chain."""

from functools import cache
from chart import skeletons
from enumerate_four import decorations
from itertools import combinations
from collections import Counter


@cache
def possible(sk, D):
    s = skeletons()[sk]
    return {tuple(x for t in row for x in t) for row in decorations(D, s)}


@cache
def maps(sk):
    _, pairs, mult, group, _ = skeletons()[sk]
    starts = [sum(mult[:i]) for i in range(len(mult))]
    return sorted({tuple(starts[j] + k for j in a for k in range(mult[j])) for p, a in group})


@cache
def bases(sk):
    vs, pairs, mult, _, _ = skeletons()[sk]
    n = len(vs)
    edges = [p for m, p in zip(mult, pairs) for _ in range(m)]
    out = []
    for J in combinations(range(len(edges)), 4):
        v = {0}
        for _ in range(n):
            for i, (x, y) in enumerate(edges):
                if i not in J and (x in v or y in v):
                    v.update([x, y])
        if len(v) == n:
            out.append(J)
    return tuple(out)


@cache
def prev(sk, ls):
    D = sum(ls) // 4
    a = skeletons()[sk]
    cuts = [sum(a[2][:j]) for j in range(len(a[2]) + 1)]
    answer = {}
    for J in bases(sk):
        if min(ls[i] for i in J) == 1:
            continue
        new = tuple(x - (i in J) for i, x in enumerate(ls))
        ordered = tuple(
            i for l, r in zip(cuts, cuts[1:]) for i in sorted(range(l, r), key=new.__getitem__)
        )
        perm = min(
            (tuple(ordered[i] for i in p) for p in maps(sk)), key=lambda p: tuple(new[i] for i in p)
        )
        canon = tuple(new[j] for j in perm)
        if canon in possible(sk, D - 1) and canon not in answer:
            answer[canon] = (J, perm)
    return answer


if __name__ == "__main__":
    for D in (4, 5):
        nums = Counter()
        for i, sk in enumerate(skeletons()):
            for ls in sorted(possible(i, D)):
                p = prev(i, ls)
                nums[i, 0 if not p else (1 if D == 4 or not any(prev(i, a) for a in p) else 2)] += 1
        print(D, sorted(nums.items()), flush=True)
