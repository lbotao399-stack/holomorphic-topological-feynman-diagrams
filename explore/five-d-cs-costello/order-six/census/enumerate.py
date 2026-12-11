"""Complete original six-loop cubic-contact census by integer degree constraints.

The row generator quotients only by permutations fixing all previous rows.
Exact individualization/refinement canonicalizes the resulting core graphs.
Every distribution of the four original external bivalent vertices is tested.
"""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, permutations, product
from math import factorial, prod
from pathlib import Path
import argparse
import hashlib
import json
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def refine(matrix, cells):
    while True:
        following = []
        for cell in cells:
            buckets = defaultdict(list)
            for vertex in cell:
                buckets[tuple(sum(matrix[vertex][j] for j in other) for other in cells)].append(vertex)
            following.extend(tuple(buckets[key]) for key in sorted(buckets))
        if len(following) == len(cells):
            return tuple(following)
        cells = following


def canonical(matrix, initial=None):
    """Canonical adjacency and all maps attaining that adjacency.

    Refinement uses integer neighbor counts; all choices in an unresolved
    cell are visited. Thus graph relabeling commutes with the complete tree.
    """
    n = len(matrix)
    best = None
    orders = []
    nodes = 0

    def visit(cells):
        nonlocal best, orders, nodes
        nodes += 1
        cells = refine(matrix, cells)
        if len(cells) == n:
            order = tuple(cell[0] for cell in cells)
            word = tuple(matrix[order[i]][order[j]] for i in range(n) for j in range(i + 1, n))
            if best is None or word < best:
                best, orders = word, [order]
            elif word == best:
                orders.append(order)
            return
        index = min((i for i, cell in enumerate(cells) if len(cell) > 1), key=lambda i: len(cells[i]))
        cell = cells[index]
        for vertex in cell:
            visit(cells[:index] + ((vertex,), tuple(v for v in cell if v != vertex)) + cells[index + 1:])

    visit(tuple(initial) if initial else (tuple(range(n)),))
    return best, tuple(orders), nodes


def from_word(word, n):
    matrix = [[0] * n for _ in range(n)]
    k = 0
    for i in range(n):
        for j in range(i + 1, n):
            matrix[i][j] = matrix[j][i] = word[k]
            k += 1
    assert k == len(word)
    return matrix


def connected(matrix, omitted=None):
    vertices = set(range(len(matrix))) - {omitted}
    reached = {min(vertices)}
    while True:
        enlarged = reached | {j for i in reached for j in vertices if matrix[i][j]}
        if reached == enlarged:
            return reached == vertices
        reached = enlarged


def row_assignments(cells, remaining, total):
    # The members of each cell have identical already assigned neighbors.
    # Sorting new multiplicities within the cell loses no graph orbit.
    options = []
    for cell in cells:
        limit = min(2, remaining[cell[0]])
        assert all(remaining[v] == remaining[cell[0]] for v in cell)
        rows = []
        for doubled in range(min(len(cell), total // 2) + 1):
            for single in range(min(len(cell) - doubled, total - 2 * doubled) + 1):
                values = (2,) * doubled + (1,) * single + (0,) * (len(cell) - doubled - single)
                if max(values, default=0) <= limit:
                    rows.append((sum(values), tuple(zip(cell, values))))
        options.append(rows)
    for selected in product(*options):
        if sum(row[0] for row in selected) == total:
            yield [item for _, entries in selected for item in entries]


def cores(n):
    matrix = [[0] * n for _ in range(n)]
    found = {}
    counts = Counter()

    def visit(vertex, remaining):
        if vertex == n:
            counts['completed_row_assignments'] += 1
            assert not any(remaining)
            if not all(connected(matrix, omitted) for omitted in [None] + list(range(n))):
                counts['not_biconnected'] += 1
                return
            key, orders, nodes = canonical(matrix)
            counts['canonical_tree_nodes'] += nodes
            if key not in found:
                found[key] = len(orders)
            else:
                assert found[key] == len(orders)
            return
        grouped = defaultdict(list)
        for future in range(vertex + 1, n):
            grouped[tuple(matrix[i][future] for i in range(vertex))].append(future)
        cells = [tuple(grouped[key]) for key in sorted(grouped)]
        for row in row_assignments(cells, remaining, remaining[vertex]):
            following = remaining.copy()
            following[vertex] = 0
            for target, multiplicity in row:
                matrix[vertex][target] = matrix[target][vertex] = multiplicity
                following[target] -= multiplicity
            if all(0 <= following[j] <= 2 * (n - vertex - 2) for j in range(vertex + 1, n)):
                visit(vertex + 1, following)
            for target, _ in row:
                matrix[vertex][target] = matrix[target][vertex] = 0

    visit(0, [3] * n)
    return found, dict(counts)


def core_edges(matrix):
    return [(i, j) for i in range(len(matrix)) for j in range(i + 1, len(matrix)) for _ in range(matrix[i][j])]


def core_automorphisms(matrix):
    key, orders, _ = canonical(matrix)
    first = orders[0]
    result = []
    for order in orders:
        mapping = [0] * len(matrix)
        for a, b in zip(first, order):
            mapping[a] = b
        assert all(matrix[i][j] == matrix[mapping[i]][mapping[j]] for i in range(len(matrix)) for j in range(len(matrix)))
        result.append(tuple(mapping))
    return result


def weighted_signature(edges, lengths, order):
    return tuple(sorted((min(order[a], order[b]), max(order[a], order[b]), length) for (a, b), length in zip(edges, lengths)))


def expanded_graph(edges, lengths, n):
    following = n
    chains = []
    for (first, last), length in zip(edges, lengths):
        chain = [first] + list(range(following, following + length - 1)) + [last]
        following += length - 1
        chains.append(chain)
    return chains, [(a, b) for chain in chains for a, b in zip(chain, chain[1:])]


def tightness(edges, n):
    # Dynamic induced-edge counts examine all subsets, including disconnected.
    neighbors = [0] * n
    for a, b in edges:
        if neighbors[a] >> b & 1:
            return False, 0, (1 << a) | (1 << b)
        neighbors[a] |= 1 << b
        neighbors[b] |= 1 << a
    counts = bytearray(1 << n)
    examined = 0
    for subset in range(1, 1 << n):
        bit = subset & -subset
        v = bit.bit_length() - 1
        rest = subset ^ bit
        counts[subset] = counts[rest] + (neighbors[v] & rest).bit_count()
        if subset.bit_count() < 2:
            continue
        examined += 1
        if 2 * counts[subset] > 3 * subset.bit_count() - 4:
            return False, examined, subset
    return True, examined, None


def graph_table(n, quiet=False):
    started = time.monotonic()
    found, generator_counts = cores(n)
    output = []
    rows = []
    inequalities = 0
    for ci, (word, expected_aut) in enumerate(sorted(found.items())):
        matrix = from_word(word, n)
        edges = core_edges(matrix)
        automorphisms = core_automorphisms(matrix)
        assert len(automorphisms) == expected_aut
        seen = set()
        before = len(output)
        rejections = Counter()
        for subdivisions in combinations_with_replacement(range(len(edges)), 4):
            counts = Counter(subdivisions)
            lengths = [1 + counts[e] for e in range(len(edges))]
            key = min(weighted_signature(edges, lengths, order) for order in automorphisms)
            if key in seen:
                continue
            seen.add(key)
            canonical_edges = [(a, b) for a, b, length in key]
            canonical_lengths = [length for a, b, length in key]
            chains, expanded = expanded_graph(canonical_edges, canonical_lengths, n)
            assert len(expanded) == len(edges) + 4
            passed, checked, violated = tightness(expanded, n + 4)
            inequalities += checked
            if not passed:
                rejections['tightness'] += 1
                continue
            identity = weighted_signature(canonical_edges, canonical_lengths, tuple(range(n)))
            stabilizer = sum(weighted_signature(canonical_edges, canonical_lengths, order) == identity for order in automorphisms)
            parallel = prod(factorial(count) for count in Counter(identity).values())
            output.append({'core': ci, 'chains': chains, 'aut': stabilizer * parallel})
        rows.append({'core': ci, 'edges': edges, 'vertex_automorphisms': len(automorphisms), 'subdivision_orbits': len(seen), 'retained': len(output) - before, 'rejected': dict(rejections)})
        if not quiet:
            print('core', ci, 'of', len(found), 'subdivision_orbits', len(seen), 'retained', len(output) - before, 'total', len(output), 'seconds', round(time.monotonic() - started, 3), flush=True)
    receipt = {'core_vertices': n, 'core_edges': 3 * n // 2, 'original_vertices': n + 4, 'original_edges': 3 * n // 2 + 4, 'geometric_loop_number': n // 2 + 1, 'core_classes': len(found), 'core_generation': generator_counts, 'original_graphs': len(output), 'induced_subset_inequalities': inequalities, 'core_rows': rows, 'automorphism_histogram': dict(sorted(Counter(record['aut'] for record in output).items()))}
    return output, receipt


def four_loop_regression():
    actual, receipt = graph_table(6, quiet=True)
    source = ROOT / 'deepen/o3/higher_orders/four-loop-graphs.json'
    supplied = json.loads(source.read_text())
    def signature(record):
        matrix = [[0] * 10 for _ in range(10)]
        for chain in record['chains']:
            for a, b in zip(chain, chain[1:]):
                matrix[a][b] = matrix[b][a] = 1
        # Degrees distinguish the original six trivalent core vertices.
        key, orders, _ = canonical(matrix, (tuple(range(6)), tuple(range(6, 10))))
        return key
    left = {signature(record): record['aut'] for record in actual}
    right = {signature(record): record['aut'] for record in supplied}
    assert len(left) == len(right) == len(supplied) == 50
    assert left == right
    assert receipt['core_classes'] == 5
    return {'all_fifty_original_graphs_and_automorphism_orders_agree': True, 'source_sha256': hashlib.sha256(source.read_bytes()).hexdigest(), 'receipt': receipt}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--core-vertices', type=int, choices=(6, 8, 10), default=10)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    regression = four_loop_regression()
    print('PASS complete original four-loop regression', flush=True)
    graphs, receipt = graph_table(args.core_vertices)
    result = {'pass': True, 'scope': 'Complete original tight cubic contact graph census; no six-loop scalar or i6 coefficient claimed.', 'four_loop_regression': regression, 'census': receipt, 'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    content = json.dumps(graphs, separators=(',', ':'), sort_keys=True) + '\n'
    result['graphs_sha256'] = hashlib.sha256(content.encode()).hexdigest()
    for path, data in ((HERE / f'graphs_{args.core_vertices}.json', content), (HERE / f'receipt_{args.core_vertices}.json', json.dumps(result, indent=2, sort_keys=True) + '\n')):
        if args.write:
            path.write_text(data)
        else:
            assert path.read_text() == data
    print('PASS complete census', receipt['original_graphs'], 'from cores', receipt['core_classes'], flush=True)


if __name__ == '__main__':
    main()
