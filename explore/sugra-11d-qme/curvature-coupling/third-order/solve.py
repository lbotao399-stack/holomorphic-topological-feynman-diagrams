"""Second-order primitive and both third-order insertion sums from integral rows."""

from collections import defaultdict
from itertools import chain
import json
from pathlib import Path
import runpy
import subprocess
import sys

from flint import fmpz_mat, nmod_mat

BASE = Path(__file__).resolve().parent
CURRENT = BASE.parents[1] / "collaboration" / "current_complex"
NEWTON = BASE.parents[3] / "notes" / "reviews" / "2026-12-13-odd-current.py"
PRIME = 1229


def matrix(rows):
    return nmod_mat(rows, PRIME)


def pivots(m):
    reduced, rank = m.rref()
    return [next(i for i, a in enumerate(v) if a) for v in reduced.tolist()[:rank]]


def primitive(rows):
    dimension = runpy.run_path(str(NEWTON))["dimension"]
    arrays = defaultdict(list)
    for line in rows.splitlines():
        tag, *v = map(int, line.split())
        arrays[tag].append(v)
    # Independent tests on the output spaces of the two equations.
    counts = []
    for tag, q, current in [(3, 7, True), (2, 6, False)]:
        m = matrix([row[:-1] for row in arrays[tag]])
        rank = m.rank()
        assert dimension(q, current) == rank
        counts.append(dict(current=current, arity=q, rows=m.nrows(),
                           witnesses=m.ncols(), rank=rank))

    # First find an arbitrary solution to both equations via one minor.
    full = arrays[0] + arrays[1]
    left = [r[:-1] for r in full]
    right = [r[-1:] for r in full]
    m = matrix(left)
    jj, ii = pivots(m), pivots(m.transpose())
    assert len(jj) == len(ii)
    square = fmpz_mat([[left[i][j] for j in jj] for i in ii])
    v = square.solve(fmpz_mat([right[i] for i in ii]))
    # Then check *all* rows in characteristic zero.
    assert fmpz_mat([[r[j] for j in jj] for r in left]) * v == fmpz_mat(right)
    nums, denominator = v.numer_denom()
    coeff = {j:int(n) for j,n in zip(jj,nums.entries()) if n}
    checks = dict(
        output_tests=counts, prime=PRIME,
        differential_rank=matrix([r[:-1] for r in arrays[0]]).rank(),
        divergence_rank=matrix([r[:-1] for r in arrays[1]]).rank(),
        combined_rank=len(jj), all_columns=m.ncols(),
        nonzero_coefficients=len(coeff),
    )
    return coeff, int(denominator), checks


def text(seq):
    return " ".join(map(str, seq))


def test_cycles(exe, coeff, denominator):
    # Import only the fixtures, weights and established inter-cycle ratio.
    sys.path[:0] = [str(CURRENT), str(CURRENT / "mixed_integration")]
    import six_conserving_nodes as balanced
    import six_vector_nodes as original
    from mixed_six_conserving import CLASS_RATIO

    samples = []
    data, _, weights = balanced.fixture()
    for w, u in weights:
        samples.append((w, data[0], u))
    n = len(samples)
    for line in (CURRENT / "mixed_six_weights.tsv").read_text().splitlines():
        w, t, mask = map(int, line.split())
        (p, u), _ = original.fields(mask, t)
        samples.append((w, p, u))
    assert n == 60 and len(samples) == 137
    payload = [str(len(coeff)), text(coeff), str(len(samples)*2)]
    for _, p, u in samples:
        for a in [0,1]:
            momenta = list(p[:9])
            momenta[2] = (a,*momenta[2][1:])
            payload.append(text(chain(*momenta, *u[:9])))
    values = subprocess.check_output([exe, "--compose"], text=True,
                                     input="\n".join(payload)+"\n").splitlines()
    assert len(values) == 2 * len(samples)
    out = []
    for count, offset in [(60, 0), (77, n)]:
        contributions = []
        for i in range(offset, offset+count):
            t0,t1 = values[2*i:2*i+2]
            row = [int(y)-int(x) for x,y in zip(t0.split(),t1.split())]
            assert len(row) == 2*len(coeff)
            contributions.append([sum(a*b for a,b in zip(coeff.values(),row[j*len(coeff):]))
                                  for j in (0,1)])
        raw = [sum(samples[i+offset][0]*v[j] for i,v in enumerate(contributions))
               for j in (0,1)]
        # Cycle factor -60480 and K represented by minus the solved current.
        numerator = 60480*sum(raw)
        assert numerator % denominator == 0
        out.append(dict(assignments=count, table_denominator=denominator,
                        terms=contributions, weighted=raw,
                        third_order_value=numerator//denominator))
    assert out[1]["third_order_value"] == CLASS_RATIO * out[0]["third_order_value"]
    return out


def main(exe):
    rows = subprocess.check_output([exe], text=True)
    coeff, denominator, checks = primitive(rows)
    labels = subprocess.check_output([exe, "--labels"], text=True).splitlines()
    assert len(labels) == checks["all_columns"]
    entries = [[i, *map(int,labels[i].split()), z] for i,z in coeff.items()]
    print(json.dumps(dict(
        checks=checks, denominator=denominator,
        columns=["orbit","first_mask","second_mask","first_triple","second_triple",
                 "distinct_terms","numerator"],
        primitive=entries,
        cycles=test_cycles(exe, coeff, denominator),
    ),indent=2))


if __name__ == "__main__":
    main(sys.argv[1])
