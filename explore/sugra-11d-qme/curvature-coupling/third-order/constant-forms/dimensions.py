"""Total-momentum quotient dimensions by Weyl sums at fourteenth roots."""
from collections import Counter
from itertools import combinations, permutations
from math import comb, prod
import json

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "uniqueness"))
from bounds import orders, partitions, symmetric, jet_dimension


def shapes():
    for s in range(6):
        for b in (0, 1):
            for word in partitions(5+2*s+b):
                if len(word) != 7:
                    continue
                x = sum(i % 2 == 0 for i in word)
                w = 7-x+b
                assert w%2 and x%2 == b
                assert (1+w)//2+x+bool(s)+4 < 14
                yield (x, s), b, tuple(Counter(word).items())


def compute():
    g = 14
    profiles = list(shapes())
    max_i = max(i for _, _, word in profiles for i, _ in word)
    cap = 0
    for (_, s), b, word in profiles:
        cap += (comb(5,s)*symmetric(10, b)
                * prod(jet_dimension(i, m) for i, m in word))
    bound = cap*(1+g)*2**20*(comb(g, 5)//g)
    assert bound > 5*symmetric(5, max_i+3)
    digits = bound.bit_length()+1
    mask = (1 << digits)-1
    mod = (1 << (g*digits))-1
    unit = [1 << (digits*i) for i in range(g)]

    def coefficients(a):
        return [(a >> (digits*i)) & mask for i in range(g)]

    def powers(a, k, exterior=False):
        result = [1]+[0]*k
        for i, t in enumerate(coefficients(a)):
            if not t:
                continue
            terms = [(comb(t,j) if exterior else symmetric(t,j))*unit[i*j % g]
                     for j in range(k+1)]
            for j in range(k, 0, -1):
                result[j] = sum(terms[b]*result[j-b] for b in range(j+1)) % mod
        return result

    # Reuse each initial product of powers in the partition sums.
    prefixes = {():0}
    steps = []
    terms = []
    for key, b, word in profiles:
        for i in range(1, len(word)+1):
            if word[:i] not in prefixes:
                prefixes[word[:i]] = len(prefixes)
                steps.append((prefixes[word[:i-1]], *word[i-1]))
        terms.append((key, b, prefixes[word]))
    maxima = Counter()
    for _, i, m in steps:
        maxima[i] = max(maxima[i], m)
    totals = Counter()
    for z in combinations(range(g), 5):
        if sum(z) % g:
            continue
        v = sum(unit[i] for i in z)
        u = sum(unit[-i] for i in z)
        h = powers(v, (max_i+2)//2+2)
        jets = {}
        for i, k in maxima.items():
            j, vector = orders(i)
            a = h[j]*u-h[j-1] if vector else h[j+1]*v-h[j+2]
            jets[i] = powers(a % mod, k, vector)
        f = powers(sum(unit[(i+j) % g] for i,j in combinations(z,2)), 1)
        trans = powers(u, 5, True)
        ker = [1]+[0]*(g-1)
        for i,j in permutations(z,2):
            ker = [k-ker[(a-i+j) % g] for a,k in enumerate(ker)]
        low = min(ker)
        weyl = sum((k-low)*v for k,v in zip(ker,unit))
        values = [1]
        for parent, i, m in steps:
            values.append(values[parent]*jets[i][m] % mod)
        pieces = Counter()
        for key, b, index in terms:
            pieces[key,b] += values[index]
        for (key,b), a in pieces.items():
            totals[key] += a*f[b]*trans[key[1]]*weyl
    result = []
    for x in range(8):
        dims = []
        for s in range(6):
            a = coefficients(totals[x,s] % mod)
            z = [a[i]-a[i+7] for i in range(7)]
            # Reduce by Phi_14(z)=z^6-z^5+z^4-z^3+z^2-z+1.
            y = [z[i]-(-1)**i*z[6] for i in range(6)]
            d,r = divmod(y[0], g**4)
            assert not r and d >= 0 and not any(y[1:])
            dims.append(d)
        q = sum(d*(-1 if s % 2 == 0 else 1) for s,d in enumerate(dims))
        assert q >= 0
        result.append(dict(vectors=x, marked_constants=x%2, dimensions=dims, quotient=q))
    return dict(profiles=len(profiles), bits_per_digit=digits, rows=result)


if __name__ == '__main__':
    print(json.dumps(compute(), indent=2))
