"""Check graph 435 on a balanced two-vertex line, using integer differences."""
import argparse
from contextlib import ExitStack
from hashlib import sha256
import gzip
import json
from math import comb, lcm, prod
from pathlib import Path

from flint import fmpq, fmpq_mat
from sympy import isprime

HERE = Path(__file__).resolve().parent
WEIGHTS = ("0", "3", "5", "7")


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def verify():
    nodes = list(range(-3, 4))
    paths = [HERE / f"shift_{j}.json" if j else HERE.parent / "cases/case_435.json"
             for j in nodes]
    rows = [json.loads(p.read_text()) for p in paths]
    original = rows[3]
    edges = original["original_edges"]
    require([i for i,e in enumerate(edges) if 7 in e] == [4,9]
            and edges[4] == [1,7] and edges[9] == [3,7]
            and original["full_balanced_sources"][7] == [1,3,-3], "Port 7")
    n = original["interpolation_nodes"]
    denominators = []
    for shift, row in zip(nodes, rows, strict=True):
        expected = [list(v) for v in original["full_balanced_sources"]]
        expected[5][0] += shift
        expected[6][0] -= shift
        require(row["full_balanced_sources"] == expected and
                all(sum(col) == 0 for col in zip(*expected)), "Balanced pencil")
        for key in ("index","original_edges","core_edges","interpolation_nodes","period_pole"):
            require(row[key] == original[key], key)
        cert, primes = row["height_certificate"], row["primes"]
        den = int(cert["denominator"])
        denominators.append(den)
        require(den > 0 and len(set(primes)) == len(primes)
                and all(isprime(p) and den % p for p in primes)
                and prod(primes) > 2*int(cert["coefficient_bound"]), "CRT")
    common = lcm(*denominators)
    factors = [(-1)**j * comb(6,j) * (common//d) for j,d in enumerate(denominators)]
    hashes = [sha256() for _ in rows]
    maxima = [0]*7
    with ExitStack() as stack:
        streams = [stack.enter_context(gzip.open(p.with_suffix(".txt.gz"), "rb")) for p in paths]
        count = 0
        for slot in zip(*streams, strict=True):
            total = 0
            for i, entry in enumerate(slot):
                hashes[i].update(entry)
                value = int(entry)
                maxima[i] = max(maxima[i],abs(value))
                total += factors[i] * value
            require(total == 0, f"Nonzero sixth source difference at slot {count}")
            count += 1
    require(count == n == 387632, "Complete dictionary size")
    for i,row in enumerate(rows):
        require(hashes[i].hexdigest() == row["integer_sha256"]
                and maxima[i] == int(row["largest_integer_coefficient"])
                and maxima[i] <= int(row["height_certificate"]["coefficient_bound"]),
                "Corrupted coefficient stream")
    values = [[fmpq(row["channels"].get(w,"0")) for w in WEIGHTS] for row in rows]
    # Interpolate without -3 and compare to that independent integrated value.
    vandermonde = fmpq_mat([[s**i for i in range(6)] for s in nodes[1:]])
    coefficients = vandermonde.solve(fmpq_mat(values[1:]))
    require(fmpq_mat([[s**i for i in range(6)] for s in nodes])*coefficients ==
            fmpq_mat(values), "Held-out channel test")
    selected = [0,1,-1,2]
    four = fmpq_mat([values[nodes.index(s)] for s in selected])
    require(four.rank() == 4 and four.inv()*four == fmpq_mat(
            [[int(i == j) for j in range(4)] for i in range(4)]), "Period rank")
    return dict(graph=435, shifts=nodes, held_out=-3, denominator=common,
                sixth_differences_zero=n, integer_sha256=[h.hexdigest() for h in hashes],
                weights=list(WEIGHTS), powers_0_through_5=[list(map(str,r))
                for r in coefficients.tolist()], witness_shifts=selected,
                determinant=str(four.det()), inverse=[list(map(str,r)) for r in four.inv().tolist()])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    output = verify()
    path = HERE / "polynomial.json"
    if args.write:
        path.write_text(json.dumps(output, indent=2)+"\n")
    elif json.loads(path.read_text()) != output:
        raise ArithmeticError("Source polynomial or certificate changed")
    print(output["sixth_differences_zero"], "zero sixth differences")
    print("Witness determinant", output["determinant"])
