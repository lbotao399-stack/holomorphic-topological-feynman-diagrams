"""Reverse constant-form equations on homogeneous ten-input symbols."""
import json
from itertools import product
from math import prod

from flint import fmpz_mat, nmod_mat

from injection import PRIME, axes, encode

# For the three selected vector waves in a five-form evaluation.
# D holds inverse coordinates of their momenta in the five-form frame.
# U holds the last four coordinates of vectors in the normalized frame.
D = ((15, 15, 10, 9, 16), (10, 3, 10, 20, 2), (20, 1, 2, 20, 6))
U = ((13, 3, 3, 7), (5, 11, 8, 9), (20, 18, 14, 14))
FORM_POSITIONS = tuple(product(*(axes(i) for i in range(5))))
OTHER = tuple(encode(row) for row in FORM_POSITIONS if len(set(row)) < 5)
DISTINCT = tuple(row for row in FORM_POSITIONS if len(set(row)) == 5)


def wedge(i, b, a):
    """Coefficients of p_i wedge e^b wedge e^a, p_5 = -sum e^j."""
    for h in (range(5) if i == 5 else (i,)):
        if h == b or h == a or a == b:
            continue
        sign = (-1)**((h > b)+(h > a)+(b > a)+(i == 5))
        yield (1 << h)+(1 << b)+(1 << a), sign


def kernel(m):
    """Eliminate the m-slot integer matrix, tracking last-slot dependencies."""
    tag = 1 << (3*m+5)
    pivots = {}
    response = []
    for i in range(m):
        for row in product(*(axes(j) for j in range(m))):
            code = encode(row)
            b = row[i]
            column = {}
            for a in axes(i):
                pos = (code + ((a-b) << (3*i))) << 5
                for mask, sign in wedge(i, b, a):
                    column[pos+mask] = sign
            if i == m-1:
                column[tag+code] = 1
            while column:
                k = min(column)
                if k >= tag:
                    response.append({key-tag: c for key, c in column.items()})
                    break
                v = column.pop(k)
                if k not in pivots:
                    assert abs(v) == 1
                    pivots[k] = column if v == 1 else {j: -a for j, a in column.items()}
                    break
                for j, a in pivots[k].items():
                    y = column.get(j, 0)-v*a
                    if y:
                        column[j] = y
                    else:
                        column.pop(j, None)
    return response, dict(columns=m*4**m, rank=len(pivots),
                          last_response_dimension=len(response))


def four_test(response):
    # The second system is obtained by switching coordinates 3 and 4.
    labels = list(product(*(axes(i) for i in range(3))))
    u, v = (3, 13, 3, 0, 7), (8, 5, 11, 8, 0)
    switch = (0, 1, 2, 4, 3)
    rows = []
    for vector, swap in ((u, tuple(range(5))), (v, switch)):
        for tensor in response:
            output = []
            for label in labels:
                base = encode(tuple(swap[j] for j in label))
                output.append(sum(vector[swap[b]] * tensor.get(base+(b << 9), 0)
                                  for b in axes(3)))
            rows.append(output)
    return fmpz_mat(rows).rank()


def rotate(u):
    return [u[i:]+u[:i] for i in range(4)]


def six_test(response):
    # Omit the 44 positions with five distinct labels. Scaling by D
    # is diagonal on the other 980 positions and does not change rank.
    at = {code: i for i, code in enumerate(OTHER)}
    assert len(OTHER) == 980 and len(DISTINCT) == 44

    def specialize(d, u):
        rows = []
        for z in response:
            values = [0] * len(OTHER)
            for code, value in z.items():
                j = at.get(code & ((1 << 15)-1))
                if j is not None:
                    values[j] += value*u[(code >> 15)-1]
            rows.append(values)
        assert fmpz_mat(rows).rank() == 295
        factors = [prod(d[(code >> (3*j)) & 7] for j in range(5)) for code in OTHER]
        return [[a*b % PRIME for a, b in zip(row, factors)] for row in rows]

    determinants = [int(fmpz_mat(rotate(u)).det()) for u in U]
    assert all(k % PRIME for k in determinants)
    aa, bb, cc = [[specialize(d, v) for v in rotate(u)] for d, u in zip(D, U)]
    # In the finite field compute the intersection of the first two row
    # spaces by matching their coefficient vectors. Every common row is
    # found this way, including when individual rows are redundant.
    trials = 0
    for a, b in product(aa, bb):
        common, k = nmod_mat(a+b, PRIME).transpose().nullspace()
        v = nmod_mat([row[:k] for row in common.tolist()[:len(a)]], PRIME)
        intersection = v.transpose() * nmod_mat(a, PRIME)
        assert len(a)+len(b)-k == 570 and intersection.rank() == 20
        for c in cc:
            assert nmod_mat(intersection.tolist()+c, PRIME).rank() == 315
            trials += 1
    assert trials == 64
    return dict(inverse_momenta=D, normalized_vectors=U, basis_determinants=determinants,
                retained_positions=len(OTHER), exact_single_rank=295,
                pair_sum_rank=570, pair_intersection=20, intersection_plus_third=315,
                tests=trials, joint_rank=885)


def remaining_columns():
    """Use the 44 remaining tensor positions in each of six different frames."""
    for i in range(6):
        others = [h for h in range(6) if h != i]
        for b in axes(i):
            for row in DISTINCT:
                choices = []
                for h, x in zip(others, row):
                    j = others[x]
                    # Coordinates of alpha_h in the basis omitting p_i
                    # are the differences alpha_{h,j} - alpha_{h,i}.
                    choices.append([(k, 1 if k == j else -1)
                                    for k in axes(h) if k in (i, j)])
                col = {}
                for term in product(*choices):
                    code = sum(k << (3*h) for h, (k, _) in zip(others, term))
                    value = prod(a for _, a in term)
                    for a in axes(i):
                        pos = (code+(a << (3*i))) << 5
                        for mask, sign in wedge(i, b, a):
                            key = pos+mask
                            col[key] = col.get(key, 0)+sign*value
                yield {key: c for key, c in col.items() if c}


def remaining_rank():
    pivots = {}
    for col in remaining_columns():
        while col:
            k = min(col)
            v = col.pop(k)
            if k not in pivots:
                scale = pow(v, -1, PRIME)
                pivots[k] = {j: a*scale % PRIME for j, a in col.items()}
                break
            for j, a in pivots[k].items():
                z = (col.get(j, 0)-v*a) % PRIME
                if z:
                    col[j] = z
                else:
                    col.pop(j, None)
        else:
            raise AssertionError("dependent column")
    assert len(pivots) == 6*4*44
    return len(pivots)


def main():
    data = dict(prime=PRIME)
    for m in (2, 4, 6):
        response, info = kernel(m)
        data[m] = info
        if m == 2:
            assert info["rank"] == info["columns"]
        elif m == 4:
            info["paired_rank"] = four_test(response)
            assert info["paired_rank"] == 4 == 2*len(response)
        else:
            info["three_systems"] = six_test(response)
            info["remaining_rank"] = remaining_rank()
    print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
