"""Recompute every scalar channel in the 419-case twistor extension."""
from collections import Counter
from hashlib import sha256
from math import prod
from pathlib import Path
import argparse
import gzip
import json
import sys
import time

from sympy import isprime

from verify_20261213_w4_family import NEW, RAW, compress, original, require

sys.path.insert(0, str(NEW.parent/'generic'))
from independent import integrate


def check(path, graph):
    r = json.loads(path.read_text())
    i = int(path.stem.split('_')[-1])
    edges, src = original(i, graph)
    core, lengths = compress(edges)
    require((r['index'],r['core']) == (i,graph['core']) and r['period_pole']==8
            and r['original_edges']==list(map(list, edges))
            and r['full_balanced_sources']==src and r['core_edges']==list(map(list, core)),
            ('Original inputs',i))
    cert = r['height_certificate']
    den, bound = int(cert['denominator']), int(cert['coefficient_bound'])
    primes = r['primes']
    require(len(set(primes))==len(primes) and prod(primes)>2*bound and den>0
            and all(isprime(p) and den%p for p in primes), ('Modulus',i))
    blob = gzip.decompress(path.with_suffix('.txt.gz').read_bytes())
    require(sha256(blob).hexdigest()==r['integer_sha256'], ('Archive',i))
    channels, slots, terms, maximum = integrate(core, lengths, blob, den)
    require(maximum==int(r['largest_integer_coefficient'])<=bound and slots==r['interpolation_nodes']
            and terms==r['nonzero_coefficients'] and channels==r['channels'], ('Integration',i))
    return [i, graph['core'], slots, terms, r['integer_sha256'], channels]


def run(watch):
    data = json.loads((RAW/'enum_d3.json').read_text())['twistor']
    original_rows = data['tree']+data['unicyclic']
    require(len(original_rows)==555, 'Original enumeration')
    seen, hashes = {}, {}
    while len(seen)<419:
        for path in sorted(NEW.glob('case_[0-9][0-9][0-9].json')):
            i = int(path.stem.split('_')[-1])
            if i in seen:
                continue
            hashes[i] = sha256(path.read_bytes()).hexdigest()
            seen[i] = check(path, original_rows[i])
            if len(seen)%10==0 or len(seen)>410:
                print(len(seen), 'integrations',file=sys.stderr,flush=True)
        if not watch:
            break
        if len(seen)<419:
            time.sleep(12)
    require(len(seen)==419 and len(list(NEW.glob('case_???.json')))==419, 'Coverage')
    for i,row in seen.items():
        path = NEW/f'case_{i:03}.json'
        require(hashes[i]==sha256(path.read_bytes()).hexdigest()
                and row[4]==sha256(gzip.decompress(path.with_suffix('.txt.gz').read_bytes())).hexdigest(),
                ('Changed input',i))
    total = Counter(row[1] for row in seen.values())
    require(total == {'K4':118,'W4':185,'W5':116}, 'Family coverage')
    ordered = [seen[i] for i in sorted(seen)]
    return dict(records=len(seen), families=dict(total), indices=sorted(seen),
                slots=sum(row[2] for row in ordered), scalar_terms=sum(row[3] for row in ordered),
                row_digest=sha256(json.dumps(ordered,sort_keys=True,separators=(',',':')).encode()).hexdigest())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--watch',action='store_true')
    args = parser.parse_args()
    print(json.dumps(run(args.watch), indent=2, sort_keys=True))
