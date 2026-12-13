"""Independent reflected finite-part replay for historical graphs 66, 67 and 68.

See 2026-12-13-v7.md for input generation and the three checks.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from math import ceil, comb, floor
from pathlib import Path
import gzip
import json
import os
import sys

os.environ['SV_WMAX'] = '9'
HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / 'explore/circuit-general/zigzag-angular'
sys.path.insert(0, str(BASE))
from integrate_z5 import lower
from boundary_words import coefficients
from ordinary_words import labels
from flint import fmpq


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def digest(x):
    return sha256(json.dumps(x, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def choose(x, n):
    return comb(x, n) if x >= 0 else (-1)**n * comb(n-1-x, n)


@lru_cache(None)
def split(i, j):
    """Laurent coefficients at 0, 1 and infinity."""
    out = [(i+t, 0, (-1)**((j+t)%2)*choose(j, t)) for t in range(-i)]
    out += [(0, j+t, choose(i, t)) for t in range(-j)]
    out += [(i+j-t, 0, (-1)**t*choose(j, t)) for t in range(i+j+1)]
    return tuple(k for k in out if k[-1])


@lru_cache(maxsize=8192)
def principal(i, j, k, l, r):
    """Expand in z at the three finite poles before splitting in b."""
    require(r >= 0, 'diagonal numerator')
    if r == 0:
        return tuple(((a, b, m, n, 0), c*v) for a, b, c in split(i, j)
                     for m, n, v in split(k, l))
    raw = Counter()
    for t in range(-i):
        for h in range(t+1):
            raw[i+t, 0, k-r-h, l, 0] += ((-1)**((j+t-h+r)%2) * choose(j, t-h)
                                        * comb(r+h-1, h))
    for t in range(-j):
        for h in range(t+1):
            raw[0, j+t, k, l-r-h, 0] += (-1)**r * choose(i, t-h) * comb(r+h-1, h)
    for t in range(i+j-r+1):
        for h in range(t+1):
            raw[i+j-r-t, 0, k+h, l, 0] += ((-1)**(t-h) * choose(j, t-h)
                                          * comb(r+h-1, h))
    for t in range(r):
        for h in range(t+1):
            raw[0, 0, k+i-h, l+j-t+h, r-t] += choose(i, h)*choose(j, t-h)
    result = Counter()
    for (a, b, u, w, s), c in raw.items():
        if c:
            for m, n, v in split(u, w):
                result[a, b, m, n, s] += c*v
    return tuple((p, v) for p, v in result.items() if v)


def parity(n, f):
    return (-1)**(n+f.upper().count('K'))


def canonical(row):
    i, j, k, l, r, n, p, q, f, c = row
    return (i, j, k, l, r, n, p, q, ''.join(sorted(f))), fmpq(c)


def reflected(rows):
    """Check conjugation on the whole input, then substitute z -> 1-z."""
    table = {}
    for row in rows:
        key, value = canonical(row)
        require(key not in table and value != 0, 'noncanonical row')
        table[key] = value
    for (i, j, k, l, r, n, p, q, f), c in table.items():
        other = (k, l, i, j, r, n, p, q, f)
        require(table.get(other) == c*(-1)**r*parity(n, f), 'conjugation')
        yield (j, i, l, k, r, n, q, p, ''.join(sorted(f.swapcase())),
               c*(-1)**((i+j+k+l+r+n)%2))


def reduction(rows, tangent):
    """Integrate in the reflected chart. Keep separate sums for all boundary terms."""
    layers = [defaultdict(fmpq) for _ in range(9)]
    borders = defaultdict(fmpq)
    simple = defaultdict(fmpq)
    diagonal = defaultdict(fmpq)
    visits = Counter()

    def insert(i, j, k, l, r, n, p, q, f, c):
        f = ''.join(sorted(f))
        part = (n, p, q, f)
        h = 2*n+p+q+sum(3 if x in 'Gg' else 4 for x in f)
        for key, v in principal(i, j, k, l, r):
            layers[h][key+part] += v*c

    def differentiated(i, j, k, l, r, part, c):
        for a, b, n, p, q, f, w in lower(*part):
            insert(i+a, j+b, k, l, r, n, p, q, f, c*fmpq(str(w)))

    for row in reflected(rows):
        insert(*row)
    for layer in reversed(layers):
        while layer:
            key, c = layer.popitem()
            if not c:
                continue
            i, j, k, l, r, n, p, q, f = key
            part = key[-4:]
            sign = parity(n, f)
            if not r:
                if -1 in (i, j):
                    if -1 in (k, l):
                        simple[i, j, k, l, *part] += c
                        continue
                    i, j, k, l, c = k, l, i, j, sign*c
                a, b = (i+1, 0) if not j else (0, j+1)
                borders[a, b, k, l, 0, *part] += c/(a+b)
                differentiated(a, b, k, l, 0, part, -c/(a+b))
                continue
            require(not (i or j), 'nonlocal diagonal')
            if r > 1:
                borders[0, 0, k, l, r-1, *part] -= c/(r-1)
                differentiated(0, 0, k, l, r-1, part, c/(r-1))
            elif sign == 1:
                # (R(b)-R(z))/(2(z-b)). Use a direct geometric sum.
                degree = k+l
                for a in range(min(0, degree), max(0, degree)):
                    m = degree-1-a
                    terms = (0, a, 0, m) if l else (a, 0, m, 0)
                    insert(*terms, 0, *part, (c if degree < 0 else -c)/2)
            elif tangent and -1 not in (k, l):
                a, b = (k+1, 0) if not l else (0, l+1)
                for u, v, w, x in ((a, b, 0, 0), (0, 0, a, b)):
                    borders[u, v, w, x, 1, *part] += c/(a+b)
                    differentiated(u, v, w, x, 1, part, -c/(a+b))
            elif (tangent and (k,l) == (0,-1) and not p and
                  (n,f) in ((3,''), (2,'k'))):
                visits[n,q,f] += 1
                insert(0, -1, 0, -1, 0, *part, c/2)
                for u, v, m, x, y, g, w in lower(n, 0, 0, f):
                    insert(u, v, 0, 0, 1, m, x, y+q+1, g, -c*fmpq(str(w))/(q+1))
            else:
                diagonal[k, l, *part] += c
    require(not any(diagonal.values()), ('uncancelled diagonal', [(k,str(c)) for k,c in diagonal.items() if c][:8]))
    summands = []
    for table, function in ((borders, coefficients), (simple, labels)):
        result = Counter()
        for key, v in table.items():
            if v:
                for name, w in function(*key).items():
                    result[name] += Q(str(v))*w
        summands.append({k: str(v) for k, v in sorted(result.items()) if v})
    answer = Counter()
    for summand in summands:
        for name, v in summand.items():
            answer[name] += Q(v)
    return dict(boundary=summands[0], simple_sum=summands[1],
                boundaries=sum(map(bool,borders.values())),
                simple_poles=sum(map(bool,simple.values())),
                logarithmic_primitives=[list(k) for k in sorted(visits)],
                channels={k:str(v) for k,v in sorted(answer.items()) if v})


@lru_cache(None)
def zeta_bounds(s):
    # Integrate the geometric expansion of 1/(1+x) around x=1/2.
    value = sum(Q(2*(-2)**j * comb(m, j), 3**(m+1)*(j+1)**s)
                for m in range(96) for j in range(m+1))
    scale = Q(2**(s-1), 2**(s-1)-1)
    return (scale*value, scale*(value+Q(1, 3**96)))


def sign_bounds(channels, denominator=2**90):
    lo = hi = Q(0)
    for label, coefficient in channels.items():
        a = b = Q(1)
        if label != '1':
            for z in label.split('*'):
                require(z in ('z3','z5','z7','z9'), ('unknown channel', label))
                l, u = zeta_bounds(int(z[1:]))
                a *= l
                b *= u
        x, y = a*Q(coefficient), b*Q(coefficient)
        lo += min(x,y)
        hi += max(x,y)
    lower = floor(lo*denominator)
    upper = ceil(hi*denominator)
    require(lower*upper > 0 and upper-lower <= 1, 'inconclusive interval')
    return dict(sign=1 if lower > 0 else -1, denominator=str(denominator),
                lower=str(lower), upper=str(upper))


def read(path):
    return json.loads(path.read_text())


def stored_case(i):
    case = read(BASE / f'case_{i}.json')
    record = read(BASE / 'original_v7.json')[str(i)]
    require(case['index'] == i and case['core'] == record['skeleton'], ('original case', i))
    require(case['sources'] == record['sources'] and case['record_sha256'] == record['record_sha256'],
            ('input archive', i))
    require(case['scalar_terms'] == record['nonzero_coefficients'] and not case['diagonal_terms'],
            ('contraction', i))
    return case


def check_case(i, args):
    from v7 import backend
    case = stored_case(i)
    if args.planes is not None:
        with gzip.open(args.planes / f'plane{i}.json.gz') as stream:
            rows = json.load(stream)
    else:
        with gzip.open(args.archives / f'case_{i:03}_polynomial.json.gz') as stream:
            record = json.load(stream)
        require(digest(record) == case['record_sha256'], ('archive hash', i))
        rows = list(backend(i).from_record(record))
        del record
    require(len(rows) == case['plane_rows'] and digest(sorted(rows)) == case['plane_sha256'],
            ('wrong plane input', i))
    answer = reduction(rows, i == 67)
    require(answer['channels'] == case['channels'], ('reflected channels', i))
    answer.update(index=i, plane_rows=len(rows), plane_sha256=case['plane_sha256'],
                  scalar_terms=case['scalar_terms'], core=case['core'],
                  interval=sign_bounds(answer['channels']))
    print('reflected graph', i, answer['channels'], 'sign', answer['interval']['sign'], flush=True)
    return answer


def level_three():
    """Check each lower-dimensional orbit through the same reflected reduction."""
    from v7 import backend
    results = []
    for i in (66, 67, 68):
        core = stored_case(i)['core']
        values = []
        for row in backend(i).reference(3, core):
            result = reduction(row['rows'], i == 67)['channels']
            require(result == row['expect'], ('level three', i, row['index']))
            values.append([row['alpha'], result])
        test = dict(index=i, core=core, orbits=len(values), values_sha256=digest(values))
        require(test == read(BASE / f'control{i}.json'), ('level three digest', i))
        results.append(test)
        print('reflected controls', i, len(values), flush=True)
    return results


def census():
    """Join the original logs, zero certificate and three later families exactly once."""
    import random
    sys.path[:0] = [str(BASE.parent / 'atlas'), str(HERE.parents[1] / 'code')]
    from graphs_enum import admissible
    from htk.graph import from_networkx

    original = []
    for i, network in enumerate(admissible(2, 5)):
        graph, _ = from_networkx(network)
        require(graph.nv == 7 and graph.root == 6 and graph.ne == 11, ('labels', i))
        rng = random.Random(1000+i)
        sources = [[rng.randint(-3, 3) for _ in range(2)] for _ in range(6)]
        sources.append([-sum(x) for x in zip(*sources)])
        original.append((list(map(list, graph.edges)), sources))
    require(len(original) == 70, 'census size')
    channels = {}
    origin = {}
    duplicated = []
    census_dir = BASE.parent / 'fiveloop'
    for name in ('run_d2.jsonl', 'run_d2_w2.jsonl'):
        for line in (census_dir / name).read_text().splitlines():
            row = json.loads(line)
            i = row['index']
            edges, sources = original[i]
            require((row['edges'], row['sources']) == (edges, sources[:-1]), ('log labels', i))
            if row['K'] is None:
                continue
            if i in channels:
                require(channels[i] == row['K'], ('duplicate', i))
                duplicated.append(i)
            else:
                channels[i] = row['K']
                origin[i] = 'original'
    require(len(channels) == 58 and len(duplicated) == 10, 'initial coverage')
    zero = next(x for x in map(json.loads, (census_dir/'source_rank/density_certificates.jsonl')
                .read_text().splitlines()) if x['family'] == 'D2' and x['index'] == 50)
    edges, sources = original[50]
    require(50 not in channels and zero['density_status'] == 'zero' and
            (zero['edges'], zero['sources']) == (edges, sources[:-1]), 'zero certificate')
    require(sources[1] == [0,0] and sum(1 in e for e in edges) == 2, 'bivalent zero')
    channels[50] = {}
    origin[50] = 'density_zero'

    def include(group, answer, data):
        i = answer['index']
        require(i not in channels, ('overlap', i))
        edges, sources = original[i]
        expected = [list(map(str, v)) for v in sources]
        require(data['original_edges'] == edges and data['sources'] == expected and
                answer['sources'] == expected, ('new labels', i))
        require(data['record_sha256'] == answer['record_sha256'] and
                not answer['diagonal_terms'], ('hash or residual', i))
        origin[i] = group
        channels[i] = answer['channels']

    star_path = BASE.parent / 'three-stars'
    data = read(star_path / 'original_57_61.json')
    for case in read(star_path / 'kernels.json')['cases']:
        if case['index'] == 65:
            path = BASE.parent / 'missing-core-scalar-20261209/case_065_polynomial.json.gz'
            with gzip.open(path) as stream:
                record = json.load(stream)
            record['record_sha256'] = digest(record)
            include('bipartite', case, record)
            del record
        else:
            include('bipartite', case, data[str(case['index'])])
    data = read(BASE / 'original_z5.json')
    for case in read(BASE / 'z5.json')['cases']:
        include('zigzag', case, data[str(case['index'])])
    data = read(BASE / 'original_v7.json')
    for i in (66, 67, 68):
        include('seven_vertices', stored_case(i), data[str(i)])
    require(set(channels) == set(range(70)), 'coverage')
    signs = {i: sign_bounds(c) for i, c in channels.items() if c}
    signature = [[i, *original[i], channels[i]] for i in range(70)]
    positive = [i for i in sorted(signs) if signs[i]['sign'] == 1]
    negative = [i for i in sorted(signs) if signs[i]['sign'] == -1]
    zero = sorted(set(range(70))-set(signs))
    absolute = sorted((min(abs(int(r['lower'])), abs(int(r['upper']))),
                       max(abs(int(r['lower'])), abs(int(r['upper']))), i) for i, r in signs.items())
    require(all(a[1] < b[0] for a, b in zip(absolute, absolute[1:])), 'absolute separation')
    print('census', len(channels), 'positive', len(positive), 'negative', len(negative),
          'zero', zero, flush=True)

    merged = read(BASE / 'historical.json')
    actual = [[x['index'], x['edges'], x['sources'], x['channels']] for x in merged['cases']]
    require(signature == actual and merged['covered'] == len(signature), 'historical mismatch')
    require(merged['increasing_nonzero_magnitudes'] == [i for _, _, i in absolute],
            'magnitude order')
    require(merged['positive'] == len(positive) and merged['negative'] == len(negative)
            and merged['zero_indices'] == zero, 'census signs')
    for row in merged['cases']:
        if row['channels']:
            v = sign_bounds(row['channels'], merged['interval_denominator'])
            require(row['sign'] == v['sign'] and
                    row['interval'] == [int(v['lower']), int(v['upper'])], ('stored interval', row['index']))
    labels = ['1', 'z3', 'z5', 'z3*z3', 'z7']
    witnesses = [57, 61, 66, 67, 68]
    require(all(set(row) <= set(labels) for row in channels.values()), 'channel labels')
    from itertools import permutations
    from math import prod
    determinant = sum((-1)**sum(x > y for j, x in enumerate(order) for y in order[j+1:]) *
                      prod(Q(channels[i].get(labels[k], '0')) for i,k in zip(witnesses, order, strict=True))
                      for order in permutations(range(5)))
    require(determinant != 0, 'alternate determinant')
    return dict(original_edges_sources_channels_sha256=digest(signature),
                alternate_witnesses=witnesses, labels=labels, determinant=str(determinant),
                duplicates=sorted(duplicated), coverage=dict(Counter(origin.values())),
                positive=positive, negative=negative, zero=zero, separated_magnitudes=len(absolute),
                intervals_sha256=digest([[i, signs[i]] for i in sorted(signs)]))


def main():
    parser = ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--planes', type=Path, help='Directory with the three archived plane inputs')
    source.add_argument('--archives', type=Path, help='Recompute from the three original polynomial archives')
    source.add_argument('--controls', action='store_true', help='Replay the 181 reflected lower controls')
    parser.add_argument('--write', action='store_true', help='Write the selected receipt')
    args = parser.parse_args()
    if args.controls:
        out = level_three()
        name = 'controls'
    elif args.planes is not None or args.archives is not None:
        out = [check_case(i, args) for i in (66, 67, 68)]
        name = 'planes'
    else:
        out = census()
        name = 'census'
    receipt = HERE / f'2026-12-13-v7-{name}.json'
    if args.write:
        receipt.write_text(json.dumps(out, sort_keys=True, indent=2)+'\n')
    else:
        require(out == read(receipt), ('receipt mismatch', name))


if __name__ == '__main__':
    main()
