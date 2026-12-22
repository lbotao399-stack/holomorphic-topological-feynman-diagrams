"""Laurent support and ordinary completion at a rank-four transverse Hessian."""
from math import comb


def partitions(total):
    # Choose distinct positive exponents, grouped by their count.
    ways = [[0]*(total+1) for _ in range(total+1)]
    ways[0][0] = 1
    for x in range(1, total+1):
        for n in range(total, x-1, -1):
            for l in range(1, x+1):
                ways[n][l] += ways[n-x][l-1]
    return ways[total]


def surviving(total, d, supported):
    ways = partitions(total)
    out = []
    for v, count in enumerate(ways):
        if not count or (v+total) % 2:
            continue
        r = 3*v-d+total+5 if supported else d-total-3*v
        if r >= 0 and r % 4 == 0:
            out.append((r//2, v, count))
    return out


def laplacian(m):
    # Invariant degree 2m. Column i is x^i y^(m-i) for the two quadratic norms.
    # Drop the common factor two in the difference of the Laplacians.
    row = [comb(2*m+2, 2*i+1) for i in range(m+1)]
    assert row == row[::-1]
    for i in range(m):
        assert row[i+1]*(i+1)*(2*i+3) == row[i]*(m-i)*(2*m-2*i+1)
    return row


for m in range(20):
    laplacian(m)
print('harmonic coefficients through horizontal degree 8')
for m in range(5):
    print(2*m, *laplacian(m))
print('k T Laurent excess / number of vertical generators / multiplicity')
for order in range(2, 26):
    T = 2*order-3
    d = T+12
    assert not surviving(T, d, False)
    assert not surviving(T, d-1, True)
    assert not surviving(T, d+1, True)
    row = surviving(T, d, True)
    assert bool(row) == (order >= 9)
    assert all(b % 6 == 4 and v == 5+4*((b-4)//6) for b, v, _ in row)
    print(order, T, row)
