"""Independent two-edge-cut census by exhaustive vertex bipartitions."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[2]/'explore/five-d-cs-costello/order-six'
FINITE = set(range(59))
SERIES = {59, 60, 61, 286, 287, 288, 383, 384, 385}


def partitions(graph):
    # Each integer records, by one bit per segment, the mod-two boundary.
    incidence = [0]*14
    edges = [(a, b) for chain in graph['chains'] for a, b in zip(chain, chain[1:])]
    assert len(edges) == 19
    for j, (u, v) in enumerate(edges):
        incidence[u] ^= 1 << j
        incidence[v] ^= 1 << j
    assert [v.bit_count() for v in incidence] == [3]*10 + [2]*4
    masks = [0]
    for v in incidence[:10]:
        masks.extend([z ^ v for z in masks])
    result = Counter()
    # Of the two sides retain the one containing vertex 10. Exclude full set.
    for label in range(1, 16, 2):
        boundary = 0
        for j in range(4):
            if label >> j & 1:
                boundary ^= incidence[j+10]
        sizes = [(boundary ^ z).bit_count() for z in masks[:1024-int(label==15)]]
        assert min(sizes) >= 2
        if label.bit_count() == 2 and 2 in sizes:
            result[label] = sizes.count(2)
    assert len(result) <= 1
    return result


def check(path):
    graphs = json.loads((ROOT/'census/graphs_10.json').read_bytes())
    assert len(graphs) == 4420
    cuts = list(map(partitions, graphs))
    stream = path.read_bytes()
    control = json.loads((ROOT/'color-spans/counts.json').read_bytes())
    assert sha256(stream).hexdigest() == control['input_sha256']
    targets, touched, retained = set(), set(), set()
    count, multiplicity = Counter(), Counter()
    digest = sha256()
    for line in stream.splitlines(keepends=True):
        i, p, row = json.loads(line)
        if i in FINITE:
            continue
        assert sorted(p)==[0, 1, 2, 3]
        label = sum(1 << j for j, x in enumerate(p) if (x<2)==(p[0]<2))
        if i in SERIES:
            assert not cuts[i][label]
            count['series_requests'] += 1
            continue
        targets.add(i)
        count['input_densities'] += 1
        count['input_coefficients'] += len(row)
        if cuts[i][label]:
            touched.add(i)
            multiplicity[cuts[i][label]] += 1
            count['removed_without_double_chain'] += all(len(chain)<4 for chain in graphs[i]['chains'])
        else:
            retained.add(i)
            count['output_densities'] += 1
            count['output_coefficients'] += len(row)
            digest.update(line)
    assert targets == retained
    count['graphs'] = len(targets)
    count['cut_graphs'] = sum(bool(cuts[i]) for i in targets)
    count['cut_graphs_without_double_chain'] = sum(
        bool(cuts[i]) and all(len(chain)<4 for chain in graphs[i]['chains']) for i in targets)
    for k, v in count.items():
        if k != 'series_requests':
            assert control['counts'][k] == v
    assert digest.hexdigest() == control['output_sha256']
    return dict(vertex_bipartitions=len(graphs)*8191,
                graphs_with_pair_cut=sum(map(bool, cuts)),
                affected_targets=len(touched), removed_requests=sum(multiplicity.values()),
                cut_multiplicities=dict(multiplicity), counts=dict(count),
                retained_sha256=digest.hexdigest())


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('stream', type=Path)
    print(json.dumps(check(parser.parse_args().stream), sort_keys=True, indent=2))
