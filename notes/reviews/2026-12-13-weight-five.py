"""Independent C11 support multiplicities and integer tests on five two-forms."""
import itertools
import json
from collections import Counter
from pathlib import Path
import runpy

calc = runpy.run_path(str(Path(__file__).with_name('2026-12-13-origin-support.py')))
unit, zero = calc['unit'], calc['zero']
powers, times, plus = calc['powers'], calc['times'], calc['plus']
spectra, shift, partitions = calc['spectra'], calc['shift'], calc['partitions']
base = (Path(__file__).resolve().parents[2] /
        'explore/sugra-11d-qme/curvature-coupling/second-order')


def rows():
    records = []
    for s in range(6):
        for b in range(6):
            y = 2*s-5-b
            if y < 0:
                continue
            for m in range(y+1):
                for jets in partitions(y+m):
                    if len(jets) != m:
                        continue
                    x = sum(t % 2 for t in jets)
                    index = sum((t//2+2*(1-t%2)) for t in jets)-s-2*b
                    h, rem = divmod(index, 5)
                    assert not rem and 1+b+x+h+4 <= 10
                    records.append([s+m-10-b, s, b, list(jets)])
    return records


def spectrum_integral():
    records = rows()
    result = [zero]*len(records)
    for z in itertools.combinations(range(11), 5):
        if sum(z) % 11:
            continue
        jet, _ = spectra(z)
        alpha = powers(tuple(int(-i % 11 in z) for i in range(11)), 5, True)
        cn = Counter((-i-j) % 11 for i, j in itertools.combinations(z, 2))
        beta = powers(tuple(cn[i] for i in range(11)), 5)
        measure = unit
        for i, j in itertools.permutations(z, 2):
            measure = plus(measure, shift(measure, i-j), -1)
        for ix, (_, s, b, jets) in enumerate(records):
            a = times(alpha[s], beta[b])
            for t, m in Counter(jets).items():
                a = times(a, jet[t][m])
            result[ix] = plus(result[ix], times(measure, a))
    for rec, r in zip(records, result):
        assert len(set(r[1:])) == 1
        n, rem = divmod(r[0]-r[1], 11**4)
        assert not rem and n >= 0
        rec.append(n)
    expected = json.loads((base/'five.json').read_text())['support']
    assert sorted(records) == sorted(expected)
    return {'profiles': len(records), 'columns': [r for r in sorted(records) if r[-1]]}


def epsilon(p):
    if len(set(p)) < len(p):
        return 0
    return (-1)**sum(i > j for i, j in itertools.combinations(p, 2))


def wedge(inputs):
    r = Counter()
    for (i, j), (a, b) in itertools.product(inputs, repeat=2):
        points = [i, j, a, b]
        if len(set(points)) == 4:
            m = 15-sum(points)
            r[m, i, a] += epsilon(points+[m])
    return r


def tests():
    # F = sum z_i dz_i wedge dz_j. In these tests each map i->j is single-valued.
    def ff(mapping, d, i, j):
        p = mapping.get(d)
        return int((i, j) == (d, p))-int((i, j) == (p, d))

    first = epsilon([2, 1, 3, 4])*epsilon([1, 3, 4, 2, 5])
    forms = {2: 4, 3: 4, 5: 1}
    c = {2: (4, 1), 4: (2, -1), 3: (5, 1), 5: (3, -1)}
    second = sum(z*c[a][1]*c[b][1]*ff(forms, c[a][0], i, c[b][0])
                 for (i, a, b), z in wedge(forms.items()).items() if a in c and b in c)
    third = 2*wedge([(1, 2), (4, 3)])[5, 1, 4]
    cyc = {1: 3, 3: 2, 2: 4, 4: 5, 5: 1}
    last = 0
    for (i, a, b), z in wedge(cyc.items()).items():
        for e, r, g in itertools.product(range(1, 6), repeat=3):
            for h in range(1, 6):
                last += 4*z*epsilon([a, g, cyc[g], e, r])*epsilon(
                    [b, g, h, r, cyc[r]])*ff(cyc, e, h, i)
    assert all([first, second, third, last])
    return [first, second, third, last]


if __name__ == '__main__':
    print(json.dumps({'integral': spectrum_integral(), 'arrows': tests()}, indent=2))
