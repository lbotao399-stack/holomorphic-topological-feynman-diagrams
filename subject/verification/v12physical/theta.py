"""D8 ordered physical edges. All determinants are over the rationals."""

from itertools import combinations, pairwise, product
from math import prod

from flint import fmpq as Q
from flint import fmpq_mat as Matrix


def sign(order):
    return (-1) ** sum(i > j for i, j in combinations(order, 2))


def physical(counts, times):
    """Integrate the 55 physical rows by Gaussian moments in vertex space."""
    # A direction has one positive and one negative wave, on different paths.
    paths = [[] for _ in counts]
    missing = [k for k, n in enumerate(counts) for _ in range(4 - n)]
    for mu, k in enumerate(missing):
        for offset, value in [(1, 1), (2, -1)]:
            paths[(k + offset) % 3].append([value * (i == mu) for i in range(4)])
    waves = [[0] * 4] + [p for path in paths for p in path]
    graph = []
    vertex_ends, ordered_ends, external = [], [], []
    vertex_ends.extend(("start", k) for k in range(3))
    v = 1
    for k, n in enumerate(counts):
        chain = [0, *range(v, v + n), 9]
        graph.extend(pairwise(chain))
        ordered_ends.append(("start", k))
        for j in chain[1:-1]:
            external.append(("field", j))
            vertex_ends.extend([("field", j), ("in", j), ("out", j)])
            ordered_ends.extend([("in", j), ("out", j)])
        ordered_ends.append(("end", k))
        v += n
    vertex_ends.extend(("end", k) for k in range(3))
    wick = sign([vertex_ends.index(end) for end in ordered_ends + external])
    assert wick == -1 and wick * (-1) ** 7 == 1
    b = Matrix([[int(i == v) - int(j == v) for v in range(9)] for i, j in graph])
    inverse_times = Matrix(11, 11)
    for e, t in enumerate(times):
        inverse_times[e, e] = Q(1, t)
    laplace = b.transpose() * inverse_times * b
    covariance = 2 * laplace.inv()
    # The holomorphic source shifts bar z. There is no bar z-bar z contraction.
    bar = 2 * b * covariance * Matrix(waves)
    form = Matrix(55, 55)
    for e, (i, j) in enumerate(graph):
        for d in range(5):
            for v in range(9):
                form[5 * e + d, 5 * v + d] = b[e, v]
            if e and d:
                form[5 * e + d, 44 + e] = -bar[e, d - 1] / times[e]

    def value(nonzero):
        # Pull back to t[0] constant, leaving dt[1] through dt[10].
        for e, (i, j) in enumerate(graph):
            if e:
                form[5 * e, 44 + e] = Q(
                    int(j in nonzero) - int(i in nonzero), 2 * times[e]
                )
        return form.det()

    # Each determinant is a homogeneous quadratic in the nine real positions.
    diagonal = [value([i]) for i in range(9)]
    moment = sum(covariance[i, i] * diagonal[i] for i in range(9))
    for i, j in combinations(range(9), 2):
        moment += covariance[i, j] * (value([i, j]) - diagonal[i] - diagonal[j])
    return moment, laplace.det() * prod(times), paths


def current_jacobian(counts, times, paths):
    """Compute the proposed answer with path currents in angular coordinates."""
    total = [
        sum(times[sum(counts[:k]) + k : sum(counts[: k + 1]) + k + 1]) for k in range(3)
    ]
    radius = 1 / sum(Q(1, t) for t in total)
    gamma = [radius / t for t in total]
    u = sum(t * s for t, s in combinations(total, 2))
    jac = radius**2 * prod(t**n for t, n in zip(total, counts)) / prod(gamma) ** 2
    columns = [
        [(gamma[row] - int(k == row)) * a for row in range(2) for a in p]
        for k, path in enumerate(paths)
        for p in path
    ]
    return Matrix(columns).det() * 4**8 * u**5 * times[0] / (2 * radius**2 * jac), u


def main():
    cases = errors = 0
    for counts in product(range(5), repeat=3):
        if sum(counts) != 8:
            continue
        for times in [list(range(1, 12)), [7, 11, 3, 1, 9, 5, 1, 2, 3, 4, 1]]:
            observed, gaussian, paths = physical(counts, times)
            predicted, angular = current_jacobian(counts, times, paths)
            assert observed == predicted != 0 and gaussian == angular
            errors += observed != (-1) ** counts[1] * predicted
            cases += 1
    assert cases == 30 and errors > 0
    print(f"D8 physical 55-row Gaussian tests {cases}, exact determinants {45 * cases}")
    print(f"Removing the radial sign fails {errors} tests")


if __name__ == "__main__":
    main()
