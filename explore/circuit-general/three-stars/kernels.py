"""Evaluate the three historical C² kernels by a single angular integral apiece."""
from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from pathlib import Path

from flint import fmpq_mat

from combine import aggregate, combine, plane
from plane import evaluate, reduce_plane
from reference import reference

HERE = Path(__file__).resolve().parent
KNOWN = HERE.parent / "missing-core-scalar-20261209"
WORDS = ("1", "z3", "z5", "z3*z3")


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def digest(data):
    return sha256(json.dumps(data, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def kernel(directory, index):
    name = f"case_{index:03d}_polynomial.json.gz"
    path = (KNOWN if index == 65 else directory) / name
    record = json.loads(gzip.decompress(path.read_bytes()))
    require(record["index"] == index and record["q"] == 7 and record["denominator"] == 60,
            "Original graph and normalization")
    if index == 65:
        expected = "869fe83663276c21248f44b7eee0d3b69eb556481fb5d360a17e47b98deb0957"
    else:
        receipts = json.loads((HERE / "original_57_61.json").read_text())
        expected = receipts[str(index)]["record_sha256"]
    require(digest(record) == expected, f"Original numerator {index}")
    products, denominator = aggregate(record)
    terms = combine(7, products, denominator)
    rows = list(plane(7, terms))
    reduction = reduce_plane(rows)
    result = evaluate(reduction)
    rational, ordinary, diagonal = reduction
    return dict(index=index, sources=record["sources"], record_sha256=expected,
                terms=len(record["terms"]), grouped_products=len(products),
                triangles=len({t for triple in products for t in triple}), plane_rows=len(rows),
                plane_sha256=digest(sorted(rows)), rational_boundary=str(rational),
                ordinary=[[list(k), str(v)] for k,v in sorted(ordinary.items())],
                diagonal_terms=len(diagonal), channels=result)


def controls():
    results = {}
    for q, count in ((2,1), (3,18), (4,429)):
        values = []
        for item in reference(q):
            value = evaluate(reduce_plane(plane(q,item["terms"])))
            target = item["expect"] if q > 2 else {"z3*z3": "36"}
            require(value == target, (q,item["index"],value,target))
            values.append([item["alpha"],value])
        require(len(values) == count, "Scalar input count")
        results[q] = dict(orbits=count, values_sha256=digest(values))
        if q == 3:
            witnesses = [values[i] for i in (0,1,2,4)]
            matrix = fmpq_mat([[row.get(w,0) for w in WORDS] for _,row in witnesses])
            require(str(matrix.det()) == "-5/24", "Period span")
            results[q].update(ordered_channels=WORDS, witnesses=witnesses, determinant=str(matrix.det()))
    return results


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--archives', type=Path, default=Path('/tmp'))
    parser.add_argument('--controls', action='store_true')
    args = parser.parse_args()
    if args.controls:
        output = controls()
    else:
        cases = [kernel(args.archives, i) for i in (57,61,65)]
        require(sum(c["terms"] for c in cases) == 598131, "Number of scalar terms")
        output = dict(cases=cases, remaining_historical_c2=[49,51,53,54,58,66,67,68])
    print(json.dumps(output, indent=2))


if __name__ == '__main__':
    main()
