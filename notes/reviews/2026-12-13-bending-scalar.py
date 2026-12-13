"""Independent formal check for the translated bend, using exact rational polynomials."""
from hashlib import sha256
from math import comb
from pathlib import Path
import json

from flint import fmpq as Q, fmpq_poly as P
import sympy as sym

DEG = 160
q = P([0, 1])   # 1/N
q2 = q*q
zero = P()
one = P([1])


def bernoulli_values(n):
    # B_j(0) from telescoping the powers, and B_j(1), B_j(2) by unit shift.
    b = [Q(1)]
    for j in range(1, n+1):
        b.append(-sum(comb(j+1, k)*b[k] for k in range(j))/(j+1))
    assert b[1] == -Q(1, 2)
    b1 = [v+int(i == 1) for i, v in enumerate(b)]
    b2 = [v+i for i, v in enumerate(b1)]
    return b, b1, b2


def mark(n, b):
    """All q powers of f_n(0,q) with the Bernoulli center supplied by b."""
    return P([2*(-1)**n*comb(n+1, k)*b[n+1-k]/(n*(n+1))
              if k >= 2 and k % 2 == 0 else Q(0) for k in range(n+2)])


def endpoint(n, b):
    # B_{n+1}(a-q) - B_{n+1}(a), b_j = B_j(a).
    return P([Q(0)]+[(-1)**k*comb(n+1, k)*b[n+1-k] for k in range(1, n+2)])


def marker_coefficients(n, b, logs):
    # Check every coefficient of the independent spectral mark s and of q.
    count = 0
    for r in range(n):
        target = (-1)**r*comb(n-1, r)*logs[n-r]
        polynomial = P([Q(2*(-1)**n*comb(n+1, k)*comb(n+1-k, r), n*(n+1))*b[n+1-k-r]
                        if k >= 2 and k % 2 == 0 else Q(0)
                        for k in range(n+2-r)])
        assert polynomial == target
        count += (n+1-r)//2
    return count


def graph_comparison(a, logs):
    root = Path(__file__).resolve().parents[2]
    data = json.loads((root/'explore/line-defects/4d-cs-crossing/fourth/variation/variation.json').read_text())
    N = sym.Symbol('N')
    def raw(n):
        return sum(sym.Rational(str(t))*N**(n-i) for i, t in enumerate(a[n].coeffs()))
    for n, (p, identity) in enumerate(data['framed_P_I']):
        assert sym.expand(sym.sympify(identity, locals={'N': N})-raw(n)) == 0
        assert sym.expand(sym.sympify(p, locals={'N': N})-(raw(n-1) if n else 0)) == 0
    x = sym.Symbol('x')
    def geometric(n, swap):
        return sum(comb(n-1, j-1)*(N*x/2)**(n-j)*raw(j-int(swap)) for j in range(1, n+1))
    fifth = json.loads((root/'explore/line-defects/4d-cs-crossing/fourth/variation/higher.json').read_text())
    for i, val in enumerate(fifth['fifth_variation_P_I']):
        amp = geometric(5, i == 0)
        assert sym.expand(amp-amp.subs(x, sym.Rational(1, 2))-sym.sympify(val, locals={'N': N, 'x': x})) == 0
    bend = json.loads((root/'explore/line-defects/4d-cs-crossing/bending/crossing.json').read_text())
    for n in range(bend['order']+1):
        assert sym.expand(raw(n)-sym.sympify(bend['scalar'][n], locals={'N': N})) == 0
        log_n = sum(sym.Rational(str(t))*N**(n-i) for i, t in enumerate(logs[n].coeffs()))
        assert sym.expand(log_n-sym.sympify(bend['log_scalar'][n], locals={'N': N})) == 0
    for key in ('transverse_P_I', 'perpendicular_P_I'):
        for n, row in bend[key].items():
            for i, val in enumerate(row):
                amp = geometric(int(n), i == 0)
                if key.startswith('perpendicular'):
                    amp = amp.subs(x, sym.Rational(1, 2))
                assert sym.expand(amp-sym.sympify(val, locals={'N': N, 'x': x})) == 0
    return {n: str(raw(n)) for n in range(1, 7)}


def check():
    b0, b1, b2 = bernoulli_values(DEG+1)
    logs, scalar = [zero], [one]
    digest = sha256()
    count = 0
    for n in range(1, DEG+1):
        f = mark(n, b1)
        logs.append(f)
        count += marker_coefficients(n, b1, logs)
        # Inversion v -> -v and crossing v -> -v-1, both at the log level.
        assert f+(-1)**n*f == (2*q**n/n if n % 2 == 0 else zero)
        assert f+(-1)**n*mark(n, b0) == zero
        # Telescoped determinant product over all rank shifts.
        fuse = (-1)**(n+1)*(endpoint(n, b2)-endpoint(n, b1))/(n*(n+1))
        assert fuse == (-1)**(n+1)*((one-q)**n-one)/n
        # Two independent scalar recursions, one not using logarithms.
        via_log = sum(j*logs[j]*scalar[n-j] for j in range(1, n+1))/n
        via_shift = -(q2*scalar[n-1]+sum(comb(n, j-1)*scalar[j] for j in range(1, n)))/n
        assert via_log == via_shift
        scalar.append(via_shift)
        digest.update((','.join(map(str, via_shift.coeffs()))+'\n').encode())
    # Direct product of the scalar with its oppositely oriented series.
    for n in range(2, DEG+1, 2):
        assert sum((-1)**j*scalar[j]*scalar[n-j] for j in range(n+1)) == q**n
    reflection = [one]
    for n in range(1, DEG+1):
        reflection.append((-1)**n*sum(comb(n-1, j-1)*scalar[j] for j in range(1, n+1)))
        assert sum(scalar[j]*reflection[n-j] for j in range(n+1)) == zero
    # Rank two, perpendicular. B is odd and A+B/2 is even.
    ranked = [val(Q(1, 2))*2**j for j, val in enumerate(scalar)]
    for n in range(1, DEG+1):
        p, i = (sum(comb(n-1, j-1)*ranked[j-t]*Q(1, 2)**(n-j)
                    for j in range(1, n+1)) for t in (1, 0))
        assert p == 0 if n % 2 == 0 else i+p/2 == 0
    return {'degree_in_inverse_spectral_variable': DEG,
            'rank_variable': 'q=1/N left formal',
            'checked_even_rank_power_slots_in_marked_logarithms': count,
            'scalar_coefficients_sha256': digest.hexdigest(),
            'framed_identity_in_hbar_over_u': graph_comparison(scalar, logs),
            'framed_graph_rows': 5,
            'fifth_angular_channels': 2,
            'rank_two_perpendicular_parity_checks': DEG,
            'crossing_graph_record_match': True}


if __name__ == '__main__':
    print(json.dumps(check(), indent=2))
