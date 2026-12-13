"""A cyclic character integral and a second-prime filtered matrix replay."""
import collections
import itertools
import json
import math
from pathlib import Path
import subprocess
import tempfile

support = (Path(__file__).resolve().parents[2] / 'explore/sugra-11d-qme'
           / 'curvature-coupling/even-weights/support')
prime = 1000003
seed = 20261213


def second_prime(source):
    """Reuse the support algorithm, splitting off its fixed-b maps."""
    edits = [
        ('104729', str(prime)),
        ('rng(1)', f'rng({seed})'),
        ('Table T(R.size());', '''Table T(R.size());
    vector<Table> pure(6, T);'''),
        ('T.put(a);', '''T.put(a);
        V same(a);
        int k=0;
        for(auto&h:profiles)if(h.q==q)for(int i=0;i<h.r;i++,k++)
          if(p.b!=h.b)same[k]=0;
        assert(k==int(same.size()));
        pure[p.b].put(same);'''),
        ('cout<<q<<" "<<T.rk<<endl;', '''cout<<q<<" "<<T.rk;
    for(auto&M:pure)cout<<" "<<M.rk;
    cout<<endl;''')]
    for a, b in edits:
        assert source.count(a) == 1, a
        source = source.replace(a, b)
    return source


def rank_replay(table):
    with tempfile.TemporaryDirectory() as tmp:
        cpp = Path(tmp)/'split.cpp'
        cpp.write_text(second_prime((support/'rank.cpp').read_text()))
        exe = Path(tmp)/'split'
        subprocess.run(['g++', '-O3', '-std=c++17', str(cpp), '-o', str(exe)],
                       check=True)
        data = ''.join(' '.join(map(str, row))+'\n' for row in table)
        lines = subprocess.check_output([str(exe)], input=data, text=True)
    return [list(map(int, line.split())) for line in lines.splitlines()]


def partitions(n, start=2):
    if not n:
        yield ()
    for t in range(start, n+1):
        for tail in partitions(n-t, t):
            yield (t,) + tail


# Arithmetic in Z[z]/(z^11 - 1). Keep all 11 coefficients throughout.
unit = (1,) + (0,)*10
zero = (0,)*11


def shift(a, r):
    k = -r % 11
    return a[k:] + a[:k]


def plus(a, b, factor=1):
    return tuple(x+factor*y for x, y in zip(a, b))


def times(a, b):
    c = [0]*11
    for j, x in enumerate(a):
        if x:
            for i, y in enumerate(shift(b, j)):
                c[i] += x*y
    return tuple(c)


def powers(spectrum, n, alternating=False):
    # Select k eigenvectors in each of the 11 eigenspaces.
    p = [unit] + [zero]*n
    for r, m in enumerate(spectrum):
        assert m >= 0
        if not m:
            continue
        for i in range(n, 0, -1):
            for k in range(1, i+1):
                count = math.comb(m if alternating else m+k-1, k)
                if count:
                    p[i] = plus(p[i], shift(p[i-k], r*k), count)
    return p


def spectra(labels):
    v = tuple(int(i in labels) for i in range(11))
    dual = tuple(v[-i] for i in range(11))
    h = powers(v, 12)
    # h_b^2 - h_{b-1} h_{b+1}, with all weights reversed.
    coeff = [unit]
    for b in range(1, 11):
        u = plus(times(h[b], h[b]), times(h[b-1], h[b+1]), -1)
        coeff.append(tuple(u[-i] for i in range(11)))
    jet = {}
    for t in range(2, 21):
        j = (t+1)//2
        if t % 2:
            spec = plus(times(h[j], dual), h[j-1], -1)
        else:
            spec = plus(times(h[j+1], v), h[j+2], -1)
        jet[t] = powers(spec, 20//t, t % 2)
    return jet, coeff


def candidate_profiles():
    for q in range(-15, 6):
        for parts in partitions(q+15):
            b = len(parts)-q-5
            if b < 0:
                continue
            x = sum(t % 2 for t in parts)
            assert (7+q-x) % 2 == 0
            h = (7+q-x)//2
            assert 0 <= b <= 10 and x+b+h+4 <= 10
            yield q, b, h, tuple(collections.Counter(parts).items())


def dimensions():
    rows = list(candidate_profiles())
    counts = [zero]*len(rows)
    num = 0
    for labels in itertools.combinations(range(11), 5):
        if sum(labels) % 11:
            continue
        num += 1
        denominator = unit
        for i, j in itertools.permutations(labels, 2):
            denominator = plus(denominator, shift(denominator, i-j), -1)
        jet, coeff = spectra(labels)
        for pos, (_, b, _, parts) in enumerate(rows):
            r = coeff[b]
            for t, multiplicity in parts:
                r = times(r, jet[t][multiplicity])
            counts[pos] = plus(counts[pos], times(denominator, r))
    assert num == 42
    result = []
    for a, (q, b, h, parts) in zip(counts, rows):
        assert len(set(a[1:])) == 1
        dimension, rem = divmod(a[0]-a[1], 11**4)
        assert not rem and dimension >= 0
        if dimension:
            assert max(dict(parts)) <= 7 and h >= 0
            result.append((q, b, dimension,
                           *(dict(parts).get(i, 0) for i in range(2, 8))))
    result.sort(key=lambda r: (-r[0], -r[1], sum(r[4::2]), *(-n for n in r[3:])))
    return len(rows), result


def summarize(candidates, table, replay):
    record = json.loads((support/'result.json').read_text())
    assert sorted(map(tuple, record['profiles'])) == sorted(table)
    incoming = {r['q']: r['incoming'] for r in record['degrees']}
    fixed = collections.Counter()
    for q, r, *split in replay:
        assert incoming[q] == r and len(split) == 6
        fixed.update({(q, b): v for b, v in enumerate(split)})
    assert set(line[0] for line in replay) == set(range(-7, 6))
    residual = []
    for b in range(6):
        for q in range(-7, 6):
            n = sum(r[2] for r in table if r[0] == q and r[1] == b)
            d = n-fixed[q, b]-fixed[q+1, b]
            assert d >= 0
            if d:
                residual.append([b, q, d])
    assert residual == [[3, -2, 1], [4, -3, 1]]
    assert sum(line[1] for line in replay) == 724
    return {'candidate_profiles': candidates,
            'positive_profiles': len(table),
            'sum_dimensions': sum(r[2] for r in table),
            'prime': prime, 'seed': seed,
            'columns': ['degree', 'total_incoming_rank'] +
                       [f'fixed_b_{b}_incoming_rank' for b in range(6)],
            'ranks': replay, 'residual_b_degree_dimension': residual}


if __name__ == '__main__':
    total, table = dimensions()
    print(json.dumps(summarize(total, table, rank_replay(table)), indent=2))
