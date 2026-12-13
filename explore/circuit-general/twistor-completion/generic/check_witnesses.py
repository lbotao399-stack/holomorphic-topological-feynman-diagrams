"""Check witness coverage, the source changes, the strict moduli and the signs."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from math import comb, isqrt, prod
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[1] / 'fiveloop'


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


@lru_cache(maxsize=None)
def prime(p):
    return p > 1 and all(p % k for k in range(2, isqrt(p)+1))


@lru_cache(maxsize=None)
def zeta_bound(s, n=64):
    # 1/(1+x) = sum_{j<n} (1-x)^j / 2^(j+1) + ((1-x)/2)^n / (1+x).
    if s == 0:
        return Fraction(1), Fraction(1)
    require(s in (3, 5, 7), "Unsupported zeta weight")
    lower = sum(Fraction((-1)**j*comb(k, j), (j+1)**s*2**(k+1))
                for k in range(n) for j in range(k+1))
    scale = Fraction(2**(s-1), 2**(s-1)-1)
    return lower*scale, (lower+Fraction(1, 2**n))*scale


def sign(channels):
    lower = upper = Fraction(0)
    for weight, coefficient in channels.items():
        values = [coefficient*z for z in zeta_bound(weight)]
        lower += min(values)
        upper += max(values)
    require(lower*upper > 0, "Sign not separated")
    return 1 if lower > 0 else -1


def check(files):
    original = json.loads((RAW/'enum_d3.json').read_text())['twistor']
    rows = original['tree'] + original['unicyclic']
    previous = {}
    for r in map(json.loads, (RAW/'source_rank/density_certificates.jsonl').read_text().splitlines()):
        if r['family'] == 'twistor' and r['density_status'] == 'zero':
            require(r['index'] not in previous, 'Duplicated zero index')
            previous[r['index']] = r
    require(len(previous) == 22, 'Historical zero census')
    seen = set()
    counts = Counter()
    digests = {}
    for family in files:
        path = HERE/f'{family}.jsonl'
        digests[path.name] = sha256(path.read_bytes()).hexdigest()
        for r in map(json.loads, path.read_text().splitlines()):
            i = r['index']
            require(i in previous and i not in seen and rows[i]['core'] == family, 'Case membership')
            seen.add(i)
            edges = previous[i]['edges']
            v = r['changed_vertex']
            sources = [x.copy() for x in previous[i]['sources']]
            require(0 <= v < len(sources) and sum(v in e for e in edges) == 2, 'Source support')
            sources[v][0] += 1
            sources.append([-sum(col) for col in zip(*sources)])
            require(r['full_sources'] == sources, 'Source perturbation or root')
            cls = rows[i]['cls']
            counts[cls] += 1
            if family == 'SP':
                value = Fraction(r['K'])
                require(value and cls == 'SP', 'Series-parallel value')
                currents = [[Fraction(c) for c in vector] for vector in r['currents']]
                require(len(currents) == 16 and all(len(c) == 3 for c in currents), 'Current shape')
                for u, source in enumerate(sources):
                    for j, x in enumerate(source):
                        div = sum(((a == u)-(b == u))*current[j]
                                  for (a, b), current in zip(edges, currents, strict=True))
                        require(div == x*value, 'Conservation')
                        counts['current_equations'] += 1
                direction = sign({0: value})
            else:
                require(cls == r['class_name'], 'Census class')
                moduli = r['primes']
                require(r['denominator'] > 0 and all(prime(p) and r['denominator'] % p for p in moduli)
                        and len(set(moduli)) == len(moduli) and prod(moduli) > 2*int(r['bound']) > 0,
                        'Strict reconstruction')
                channels = {int(w): Fraction(c) for w, c in r['channels'].items()}
                maximum = 0 if cls == 'B' else 2*int(cls[1:])+1
                require(all(channels.values()) and max(channels) == maximum, 'Top coefficient')
                direction = sign(channels)
                lo, hi = map(Fraction, r['enclosure'])
                require(0 < lo <= hi if direction > 0 else lo <= hi < 0, 'Archive sign')
                counts['wheel_terms'] += r['terms']
                counts['wheel_slots'] += r['slots']
            counts['positive' if direction > 0 else 'negative'] += 1
    require(seen == {i for i in previous if rows[i]['core'] in files}, 'Missing records')
    return dict(checked=len(seen), totals=dict(counts), archive_sha256=digests)


if __name__ == '__main__':
    print(json.dumps(check(('SP', 'K4', 'W4', 'W5')), sort_keys=True, indent=2))
