"""Build the normalized seven-input primitive and certify all Ward identities."""

from hashlib import sha256
from itertools import islice
import json
from math import gcd
from pathlib import Path
from subprocess import check_output, Popen, PIPE
import sys

from flint import fmpz_mat, nmod_mat
from dimensions import compute

HERE = Path(__file__).resolve().parent
TESTS = (51, 1920, 540, 7296, 605, 3060, 107, 96)
BUDGET = (100, 5000, 3500, 14500, 2000, 8000, 100, 100)
PILOT = {7: 390, 5: 660, 3: 540, 1: 60}


def rank_checks(source):
    dimensions = compute()
    assert dimensions == json.loads((HERE / "dimensions.json").read_text())
    columns = {}
    witness = []
    for x in range(8):
        target = dimensions["rows"][x]["quotient"]
        header, selection = source(x, target)
        assert header == [x, 7+x%2, target]
        assert len(selection) == target and sorted(set(selection)) == selection
        assert selection[-1] < BUDGET[x]
        entry = dict(vectors=x, tests=TESTS[x], prime=11, rank=target)
        if x%2:
            # All output positions use these same test inputs.
            entry.update(first_passing_trial=selection[-1],
                         serial_sha256=sha256(" ".join(map(str, selection)).encode()).hexdigest())
        else:
            columns[x] = selection
            entry.update(basis=selection)
        witness.append(entry)
    return columns, witness


def build_columns(exe, x, target):
    data = check_output([exe, str(x), str(TESTS[x]), str(BUDGET[x]), str(target)], text=True)
    return tuple(list(map(int, s.split())) for s in data.splitlines())


def build_rows(exe, x, columns):
    # Odd x is the number of vector slots in the constant-form identity.
    rows = [columns[i] for i in (x-1, x+1) if i in columns]
    payload = "".join(f"{len(v)} " + " ".join(map(str, v)) + "\n" for v in rows)
    with Popen([exe, str(x), str(TESTS[x])], text=True, stdin=PIPE, stdout=PIPE) as child:
        child.stdin.write(payload)
        child.stdin.close()
        yield from child.stdout
        assert child.wait() == 0


def solve(x, count, stream, source):
    previous, denominator = source
    size = count+len(previous)
    total = TESTS[x]+(390 if x == 7 else 0)
    digest = sha256()

    def rows():
        for line in stream:
            row = list(map(int, line.split()))
            assert len(row) == size
            digest.update(line.encode())
            yield row

    iterator = rows()
    trial = list(islice(iterator, PILOT[x]))
    reduced, rank = nmod_mat([v[:count] for v in trial], 1229).transpose().rref()
    assert rank == count
    indices = [next(j for j, a in enumerate(v) if a) for v in reduced.tolist()]
    square = fmpz_mat([trial[j][:count] for j in indices])
    values = fmpz_mat([trial[j][count:] for j in indices]) * fmpz_mat([[i] for i in previous])
    answer = square.solve(values)
    nums, factor = answer.numer_denom()
    # Check the exact null vector of the concatenated matrix in small batches.
    relation = fmpz_mat([[i] for i in nums.entries()] + [[-factor*i] for i in previous])
    checked = 0
    batch = trial
    while batch:
        assert (fmpz_mat(batch)*relation).is_zero()
        checked += len(batch)
        batch = list(islice(iterator, 96))
    assert checked == total
    numerators = list(map(int, nums.entries()))
    q = int(factor)*denominator
    common = gcd(*numerators, q)
    numerators = [a//common for a in numerators]
    q //= common
    receipt = dict(forms=8-x, vectors=x-1, rank=rank, equations=total,
                   table_sha256=digest.hexdigest(), denominator=q,
                   nonzero=sum(bool(a) for a in numerators), numerators=numerators)
    return (numerators, q), receipt


def replay(get_columns, get_rows):
    columns, ranks = rank_checks(get_columns)
    result = []
    source = ([1], 1)
    for x in (7, 5, 3, 1):
        source, proof = solve(x, len(columns[x-1]), get_rows(x, columns), source)
        result.append(proof)
    return dict(rank_certificates=ranks, positive_current_primitive=result)


if __name__ == "__main__":
    rank, equations = sys.argv[1:]
    certificate = replay(lambda x, n: build_columns(rank, x, n),
                         lambda x, cols: build_rows(equations, x, cols))
    print(json.dumps(certificate, separators=(",", ":")))
