"""Strict convergence before source, color, fraction or symmetry sums."""
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'explore/five-d-cs-costello/order-six/quadratic'
sys.path.insert(0, str(BASE))
import calculate


DRIVER = r"""
int main(){
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    Graph g;
    for(auto b : g.bases) {
        int code=0;
        for(int e : b)code|=1<<e;
        cout<<code<<" ";
    }
    cout<<"\n";
    for(auto &item:g.bare())cout<<item.first<<" ";
    cout<<"\n";
}
"""


def check(condition, label):
    if not condition:
        raise ArithmeticError(str(label))


def rank(edges, mask):
    # Remove nonselected edges. Each connected component contributes
    # vertices minus one to the graphic rank, including isolated vertices.
    labels = list(range(6))
    for index, (u,v) in enumerate(edges):
        if mask & (1<<index):
            a, b = labels[u], labels[v]
            labels = [b if j == a else j for j in labels]
    return mask.bit_count() - 6 + len(set(labels))


def exponents(code):
    powers = []
    for _ in range(8):
        code, digit = divmod(code,5)
        powers.append(digit)
    check(code == 0, 'invalid base-five exponent')
    powers.reverse()
    powers.append(9-sum(powers))
    check(0 <= min(powers) <= max(powers) <= 2, 'bare degrees')
    return powers


def graph(index, binary, probes):
    red = calculate.Reduction(calculate.graphs[index])
    edges = tuple((int(i),int(j)) for i,j in red.core)
    ranks = {mask:rank(edges,mask) for mask in range(512)}
    checks = [(mask,b) for mask,b in ranks.items() if b and mask != 511]
    # Deleting a four-set from the six-vertex graph must leave a tree.
    bases = {mask for mask in ranks if mask.bit_count() == 4 and ranks[511 ^ mask] == 0}
    check(bases and all((mask & base).bit_count() >= b for base in bases for mask,b in checks),
          'basis rank loss')
    moments = calculate.moment_data(red)
    support = set()
    counts = []
    for sources in probes:
        payload = calculate.pack(red, sources, [], moments)
        result = subprocess.run([binary], input=payload, capture_output=True, text=True, check=True)
        raw, codes = result.stdout.splitlines()
        computed = list(map(int, raw.split()))
        check(len(computed) == len(bases) and set(computed) == bases, 'all core bases')
        entries = list(map(int, codes.split()))
        counts.append(len(entries))
        support.update(entries)

    shifts = np.array([len(chain)-1 for chain in red.chains], dtype=np.int32)
    check(sum(shifts) == 13, 'chain lengths')
    margin = None
    if support:
        vectors = np.array([exponents(v) for v in sorted(support)], dtype=np.int32) + shifts
        incidence = np.array([[(mask>>e)&1 for mask,b in checks] for e in range(9)],dtype=np.int32)
        bounds = np.array([11*b for mask,b in checks],dtype=np.int32)
        check(np.all(vectors.sum(axis=1)==22) and vectors.min() >= 1, 'homogeneity')
        margin = int(np.min(2*(vectors@incidence)-bounds))
        check(margin > 0, (index, margin))
    return dict(graph=index, cyclic_proper_sets=len(checks), bases=len(bases),
                all_probe_nonzero_bare_powers=counts,
                union_nonzero_bare_powers=len(support),
                union_sha256=sha256(json.dumps(sorted(support)).encode()).hexdigest(),
                minimum_twice_margin=margin)


def audit():
    chosen = {}
    for sources in permutations(calculate.probe):
        minors = [a*d-b*c for i,(a,b) in enumerate(sources) for c,d in sources[i+1:]]
        sign = next(v for v in minors if abs(v)==1)
        chosen.setdefault(tuple(sign*n for n in minors),sources)
    with TemporaryDirectory() as directory:
        source = Path(directory) / 'support.cpp'
        binary = Path(directory) / 'support'
        # Keep the original class definition and replace the CLI alone.
        header, marker, _ = (BASE / 'quadratic.cpp').read_text().partition('\nint main()')
        check(marker, 'original main missing')
        source.write_text(header + DRIVER)
        subprocess.run(['g++','-O3','-std=c++17','-I',str(BASE),
                        '-fsanitize=signed-integer-overflow','-fno-sanitize-recover=all',
                        str(source),'-o',str(binary)],check=True)
        rows = []
        for index in range(50):
            rows.append(graph(index, str(binary), list(chosen.values())))
            print(index, rows[-1]['union_nonzero_bare_powers'], rows[-1]['minimum_twice_margin'],
                  file=sys.stderr, flush=True)

    return dict(probe_representatives=list(chosen.values()), graphs=rows,
                minimum_twice_margin=min(x['minimum_twice_margin'] for x in rows
                                         if x['minimum_twice_margin'] is not None),
                bare_inequalities=sum(x['cyclic_proper_sets']*x['union_nonzero_bare_powers'] for x in rows),
                basis_inequalities=sum(x['cyclic_proper_sets']*x['bases'] for x in rows),
                universal_for_both_order_six_decorations=True)


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2, sort_keys=True))
