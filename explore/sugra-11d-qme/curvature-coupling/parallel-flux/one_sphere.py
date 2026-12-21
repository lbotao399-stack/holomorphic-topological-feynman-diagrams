"""One active sphere, exact spin-zero masses for arbitrary degree and period ratio."""
import sympy as s

m, n, lam, x, y, t, z = s.symbols("m n lambda x y t z")
eye, unit = s.eye(3), s.ones(3)
flux = s.sqrt(3)*s.Matrix([m, n, 1])
dual = s.sqrt(3)*s.Matrix([m, n, -1])
squared = s.Matrix([i*i for i in flux])
diagonal = s.diag(*flux)
kinetic = 4*eye + 8*unit/3
slope = 4*unit/3 - 4*eye


def on_circle(expr):
    return s.rem(s.cancel(expr).as_numer_denom()[0], n*n + m*m - 1, n)


def zero(matrix):
    assert not any(on_circle(entry) for entry in matrix)


def action_hessian():
    # y_i = exp(u_i). Take the two derivatives in u at the origin via exponents.
    radii = s.symbols("r1:4", positive=True)
    volume = s.prod(radii)
    potential = volume**(-s.Rational(4, 3))*sum(
        -2/r**2 + b*b*r**4/(2*volume**4) for r, b in zip(radii, dual))
    coupling = s.Matrix([volume**s.Rational(4, 3)/r**4 for r in radii])
    energy = potential + squared.dot(coupling)/2
    origin = dict.fromkeys(radii, 1)
    zero(coupling.jacobian(radii).subs(origin)-slope)
    assert on_circle(potential.subs(origin)+3) == 0
    zero(s.Matrix([energy.diff(r) for r in radii]).subs(origin))
    hessian = s.hessian(energy, radii).subs(origin)
    curvature = -4*unit/3 - 2*eye
    magnetic = 4*eye - 16*unit/3
    result = (-2*curvature**2
              + (magnetic*diagonal**2*magnetic + slope*diagonal**2*slope)/2)
    zero(hessian-result)
    return result


def masses():
    hessian = action_hessian()
    top = (lam*eye+kinetic.inv()*hessian).row_join(
        -lam*kinetic.inv()*slope*diagonal).row_join(-kinetic.inv()*slope*squared/2)
    mid = (-diagonal*slope).row_join(lam*eye+dual*dual.T).row_join(2*flux)
    end = (-2*squared.T*slope/3).row_join(2*lam*flux.T/3).row_join(s.Matrix([[lam+6]]))
    matrix = top.col_join(mid).col_join(end)
    lift = s.eye(6).col_join(s.zeros(1, 3).row_join(2*flux.T/3))
    dipole = (matrix.subs(lam, 2)*lift)[:6, :]
    zero(matrix.subs(lam, 2)*lift - lift*dipole)

    metric = s.diag(kinetic, lam*eye + lam*flux*flux.T/(lam-2),
                    (6*lam-3)/(2*(lam-2)))
    metric[3:6, 6] = -3*lam*flux/(2*(lam-2))
    metric[6, 3:6] = metric[3:6, 6].T
    dipole_metric = s.diag(kinetic, 2*eye+flux*flux.T/3)
    zero(metric*matrix-matrix.T*metric)
    zero(dipole_metric*dipole-dipole.T*dipole_metric)
    print("stationarity, constraint and both symmetrizers: exact")
    return matrix, dipole


def invariant(matrix):
    # Rescale transverse potentials by the incident flux to do polynomial
    # algebra in m^2,n^2. The characteristic polynomial extends to mn=0.
    size = matrix.rows
    transform = s.diag(eye, diagonal, s.eye(size-6))
    r = s.Symbol("r")
    polynomial = (transform*matrix*transform.inv()).applyfunc(
        lambda v: s.cancel(v).subs({m*m: r, n*n: 1-r}))
    assert not polynomial.has(m, n)
    det = polynomial.charpoly(x).as_expr()
    reduced = s.rem(det, r*r - r + t, r)
    assert r not in reduced.free_symbols
    return reduced


def main():
    assert not flux.dot(dual).subs(n**2, 1-m**2)
    matrix, dipole = masses()
    high, low = map(invariant, (matrix, dipole))
    assert (high.subs(lam, 2)-x*low).expand() == 0
    print("extra trace eigenvalue at lambda=2 removed")
    print("dipole det(x I - M)", low.collect(t))
    coefficients = s.Poly(low.subs(x, -y), y).all_coeffs()
    assert all(all(c > 0 for c in s.Poly(b, t).coeffs()) for b in coefficients[:-1])
    assert s.expand(coefficients[-1]-6912*(4*t-1)) == 0
    assert low.subs(x, -s.Rational(1, 2)) == (5304384*t+179305)/64
    print("dipole at -1/2", low.subs(x, -s.Rational(1, 2)))
    print("dipole for 3:4:5", low.subs(t, s.Rational(144, 625)).factor())
    shifted = s.Poly(-high.subs({x: -y, lam: z+6}), y, z, t)
    assert min(shifted.coeffs()) == 1 and len(shifted.terms()) == 54
    assert shifted.coeff_monomial(1) == 414720
    for k in range(8):
        row = s.Poly(shifted.as_expr().coeff(y, k), z, t)
        print("degree", k, "nonzero", len(row.terms()), "minimum", min(row.coeffs()),
              "constant", row.coeff_monomial(1))
    print("lambda >= 6: all seven eigenvalues positive")
    print("longitudinal mode: lambda+6")


if __name__ == "__main__":
    main()
