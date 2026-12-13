"""At each historical wheel zero, change one allowed source and rebalance the root."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
from fractions import Fraction
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "notes/reviews"))
from verify_20261213_w4_family import BASE, compress, integrate as integrate_w4, require
from independent import integrate as integrate_other

sys.path.insert(0, str(BASE / "twistor-completion"))
import complete
from geometric_interpolation import reconstruct
from joint_denominator import coefficient_certificate
from mixed_orbit_cubature import MixedOrbitSampler

CHANGES = {
    55: 10, 57: 9, 66: 7, 88: 6, 171: 6, 176: 6, 179: 9, 187: 8, 199: 9, 228: 9,
    286: 6, 298: 6, 321: 6, 322: 6, 334: 9,
    487: 7, 535: 5, 553: 7,
}


def run(target, indices, threads):
    rows, _ = complete.census()
    complete.VectorSampler = MixedOrbitSampler
    for family, i, graph, sources in complete.input_cases():
        if family != 'twistor' or i not in CHANGES:
            continue
        if rows[i]['core'] != target or indices and i not in indices:
            continue
        vertex = CHANGES[i]
        require(sum(vertex in e for e in graph.edges) == 2, 'Source off support')
        sources[vertex][0] += 1
        reduction = complete.SeriesReduction(graph, sources)
        cert = coefficient_certificate(reduction)
        print('Witness', i, file=sys.stderr, flush=True)
        with redirect_stdout(sys.stderr):
            values, primes = reconstruct(reduction, cert, threads=threads)
            record = complete.inspect(i, reduction, values, primes, certificate=cert)
        core, lengths = compress(graph.edges)
        integrate = integrate_w4 if target == "W4" else integrate_other
        channels, slots, terms, _ = integrate(core, lengths, complete.encode(values), cert['denominator'])
        require(channels == record['channels'] and slots == record['interpolation_nodes']
                and terms == record['nonzero_coefficients'], 'Independent term sum')
        top = 0 if rows[i]['cls'] == 'B' else 2*int(rows[i]['cls'][1:])+1
        require(Fraction(channels[str(top)]) and max(map(int, channels)) == top,
                'Missing top channel')
        print(json.dumps(dict(index=i, changed_vertex=vertex, full_sources=record['full_balanced_sources'],
                              class_name=rows[i]['cls'], primes=primes, denominator=cert['denominator'],
                              bound=cert['coefficient_bound'], slots=slots, terms=terms,
                              integer_sha256=record['integer_sha256'], channels=channels,
                              enclosure=record['enclosure']), sort_keys=True), flush=True)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('target', choices=('K4', 'W4', 'W5'))
    parser.add_argument('indices', nargs='*', type=int)
    parser.add_argument('--threads', type=int, default=2)
    args = parser.parse_args()
    run(args.target, args.indices, args.threads)
