"""Exact affine identities and grade bounds for regular grounded contacts."""

from itertools import product


def check(r, d, k, j, b, transverse_x, ell, transverse_root):
    edges = 12 * r + 1
    others = 10 * r + 1
    genus = (edges - d) - others + 1
    assert genus == 2 * r + 1 - d
    xflags = edges - k + b
    potentials = 3 * others + 2 * j - xflags
    forms = potentials - (edges - (d - k))
    twice_volumes = 2 * j - others + potentials
    assert forms == 6 * r + 1 + 2 * j + d - b
    assert twice_volumes == 8 * r + 1 + 4 * j + k - b
    spare = (
        twice_volumes
        + 2 * (b - transverse_x + d - k - transverse_root)
        - 2 * (forms - ell)
    )
    assert spare == 3 * b + 2 * ell - 2 * transverse_x - 2 * transverse_root - (4 * r + 1 + k)
    weight = 2 * b - transverse_x + 2 * ell - 2 * k - (d - k) - transverse_root
    assert 3 * weight == (
        4 * genus - 2 + d - k + transverse_x + 2 * ell + transverse_root + 2 * spare
    )
    short = 3 * b + 2 * ell - 3 * k - 2 * (d - k)
    assert short == 2 * genus - 1 + 2 * transverse_x + 2 * transverse_root + spare
    return genus, weight, short, spare


# Each identity is affine in all eight variables. Test the origin and basis.
check(*([0] * 8))
for slot in range(8):
    check(*(int(i == slot) for i in range(8)))
print("flag, volume and both weight identities verified on an affine basis")

for r in range(5):
    valences = (1,) if r == 0 else range(2, 2 * r + 2)
    count = 0
    for d in valences:
        for k, b in product(range(d + 1), range(6 * r + 2 + d)):
            if (b + k) % 2 == 0:
                continue
            forms = 6 * r + 1 + d - b
            for tx, ell, a in product(range(b + 1), range(forms + 1), range(d - k + 1)):
                genus, w, short, spare = check(r, d, k, 0, b, tx, ell, a)
                if spare < 0:
                    continue
                count += 1
                assert w >= genus and short >= 2 * genus - 1
                if w <= 2:
                    assert d >= 2 * r - 1
    print("loops", 2 * r, "classical flag profiles satisfying the index bound", count)

for terms in range(1, 6):
    allowed = [n for n in range(-15, 10, 4) if 3 * n >= 1 - 2 * terms]
    print("operators", terms, "least exterior change from second weight", min(allowed))
    assert min(allowed) == (1 if terms <= 4 else -3)
