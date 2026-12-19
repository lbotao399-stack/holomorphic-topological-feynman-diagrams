"""Compare root strings with the original structure constants and four theta sums."""

from fractions import Fraction
from math import comb, factorial, prod
from pathlib import Path
import sys

import numpy as np

from cartan import root_sum, root_triples, wave_determinant, plane_anomaly

ROOT = next(p for p in Path(__file__).resolve().parents if (p / ".htp-root").exists())
sys.path.insert(0, str(ROOT / "explore/taxonomy/cs-class"))
import cartan_lib as old  # noqa: E402
import colour  # noqa: E402
import lie  # noqa: E402
from common import PRIMES  # noqa: E402


def data(algebra):
    """Use only the roots and the Cartan metric in the predicted answer."""
    roots = [tuple(map(int, r)) for r in algebra.wt if any(r)]
    assert len(set(roots)) == len(roots)
    g = algebra.G.tocsr()[algebra.cartan, :][:, algebra.cartan].toarray()
    return roots, {
        r: Fraction(int(np.array(r) @ g @ np.array(r)), int(algebra.s)) for r in roots
    }


def check_strings(algebra, roots, lengths):
    """Compare against products f_lower f_upper, including non-simply laced strings."""
    prime = PRIMES[0]
    predicted = dict(root_triples(roots, lengths))
    counts = dict.fromkeys(predicted, 0)
    weights = [tuple(map(int, r)) for r in algebra.wt]
    for i, j, k, w in zip(*old.structure_triples(algebra, prime)):
        triple = [weights[i], weights[j], weights[k]]
        if not all(any(r) for r in triple):
            continue
        assert not any(map(sum, zip(*triple)))
        reverse = [tuple(-v for v in r) for r in triple]
        key = min(tuple(sorted(triple)), tuple(sorted(reverse)))
        assert old.fmod(-predicted[key], prime) == int(w)
        counts[key] += 1
    assert all(count == 12 for count in counts.values())
    return sum(counts.values())


def check_algebras():
    prime = PRIMES[0]
    strings = cases = 0
    for name in (
        "A1",
        "A2",
        "A3",
        "A5",
        "B2",
        "B4",
        "C3",
        "C4",
        "D4",
        "D5",
        "G2",
        "F4",
        "E6",
        "E7",
        "E8",
    ):
        algebra = lie.build(name)
        roots, lengths = data(algebra)
        strings += check_strings(algebra, roots, lengths)
        detector = old.Detector(algebra, prime)
        rng = np.random.default_rng(100)
        samples = []
        for _ in range(3):
            h, p = detector.sample(rng)
            value = root_sum(roots, lengths, h.tolist(), p.tolist())
            assert old.fmod(value, prime) == detector.o_prime(h, p)
            if h.shape[1] == 2:
                det = wave_determinant(*h.T.tolist(), p.tolist())
                ratio = {"A2": 81, "B2": 32, "G2": Fraction(256, 3)}[name]
                assert value == det * ratio
            samples.append(str(value))
            cases += 1
        assert any(v != "0" for v in samples) == (name != "A1")
        print(name, *samples)
    print("ordered nonzero root triples", strings, "original graph sums", cases)


def check_families():
    rng = np.random.default_rng(123)
    h0 = rng.integers(-4, 5, size=(8, 3))
    p = rng.integers(-4, 5, size=(7, 4))
    p = np.vstack([p, -p.sum(axis=0)]).tolist()
    families = {
        "D": (lambda n: lie.so_tr(2 * n), Fraction(267538073, 149558016)),
        "B": (lambda n: lie.so_tr(2 * n + 1), Fraction(192759065, 149558016)),
        "C": (lie.sp_tr, Fraction(-2125390183, 149558016)),
        "A": (lambda n: lie.sl_tr(n + 1), Fraction(-4094010517, 212663223)),
    }
    for name, (make, old_zero) in families.items():
        values = []
        for n in (4, 5, 8):
            roots, lengths = data(make(n))
            h = np.pad(h0, ((0, 0), (0, n - 3))).tolist()
            values.append(root_sum(roots, lengths, h, p))
            for dim in (2, 4, 6):
                x, y = ([1, 0] + [0] * (n - 2), [0, 1] + [0] * (n - 2))
                expected = {
                    "D": 2 * n - 4,
                    "B": 2 * n - 3,
                    "C": 2 * n - 4 + 2 ** (dim + 1),
                }
                if name == "A":
                    xx, yy = x + [0], y + [0]
                    expected["A"] = (-1) ** (dim // 2) * plane_anomaly(
                        [xx[i] - xx[i - 1] for i in range(n + 1)],
                        [yy[i] - yy[i - 1] for i in range(n + 1)],
                        dim,
                    )
                waves = np.eye(dim, dtype=int)
                momenta = np.vstack([waves, -waves]).tolist()
                value = root_sum(roots, lengths, [x] * dim + [y] * dim, momenta)
                assert value == (-1) ** (dim // 2) * expected[name]
        slope = values[1] - values[0]
        assert values[2] == values[0] + 4 * slope
        assert 4 - values[0] / slope == old_zero
        print(name, "old probe slope", slope, "zero", old_zero)


def check_theta():
    """Direct shuffle on a two-colour wave basis. Do not use the generating series."""
    count = 0
    for h in range(2, 22, 2):
        total = 0
        for r in range(h + 1):
            for s in range(r, h + 1):
                t = 2 * h - r - s
                if not s <= t <= h:
                    continue
                shape = (r + 1, s + 1, t + 1)
                assert colour.standard_sigma(shape) == -1
                aut = 2 * prod(factorial(shape.count(x)) for x in set(shape))
                kernel = Fraction(
                    (-1) ** (comb(h, 2) + shape[0] * shape[1] + 1)
                    * 2
                    * factorial(h + 1),
                    factorial(2 * h + 2),
                )
                for m in (r, s, t):
                    kernel *= Fraction(
                        factorial(2 * h - 2 * m), factorial(h - m) * factorial(m)
                    )
                # alpha X=1, beta Y=1, alpha Y=beta X=0, gamma=-alpha-beta.
                # Allocate r X's to path 1 and s Y's to path 2. The missing
                # labels in the two lists must be disjoint on path 3.
                coefficient = (
                    (-1) ** (s * (h - r) + t)
                    * comb(h, r)
                    * comb(r, h - s)
                    * factorial(r)
                    * factorial(s)
                    * factorial(t)
                )
                total += kernel * coefficient / aut
                count += 1
        assert total == Fraction((-1) ** (h // 2), 12)
    print("theta orbits with original Wick order", count)


if __name__ == "__main__":
    check_theta()
    check_algebras()
    check_families()
