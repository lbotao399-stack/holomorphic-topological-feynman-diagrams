"""Five letters, three coefficient slots, no standard representation in H_1."""

from collections import Counter
from itertools import combinations, permutations


def column(distinguished, pair, others, shift):
    out = Counter()
    for sign in (1, -1):
        words = (pair[::sign], (others[0],), (others[1],))
        for k, sgn in [(shift, 1), (shift + 1, -1)]:
            q = words[k:] + words[:k]
            for i in range(3):
                for sign_lie in (1, -1):
                    w = q[i]
                    rep = (
                        (distinguished,) + w if sign_lie == 1 else w + (distinguished,)
                    )
                    out[q[:i] + (rep,) + q[i + 1 :]] += sign_lie * sign * sgn
    return out


pivot = {}
prime = 1009
for d in range(5):
    left = set(range(5)) - {d}
    for pair in combinations(sorted(left), 2):
        for others in permutations(sorted(left - set(pair))):
            for shift in (0, 1):
                col = {
                    k: v % prime
                    for k, v in column(d, pair, others, shift).items()
                    if v % prime
                }
                while col:
                    k = min(col)
                    if k not in pivot:
                        unit = pow(col[k], -1, prime)
                        pivot[k] = {u: v * unit % prime for u, v in col.items()}
                        break
                    c = col[k]
                    for u, v in pivot[k].items():
                        t = (col.get(u, 0) - c * v) % prime
                        if t:
                            col[u] = t
                        elif u in col:
                            del col[u]
                else:
                    raise AssertionError("dependent")
assert len(pivot) == 120
print("three-slot action rank on the image of 1-(123)", len(pivot))
