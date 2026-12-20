"""Literal Weyl blocks, Wick map and component checks. No project imports."""

from hashlib import sha256
from pathlib import Path

from sympy import I, Matrix, Rational, diag, expand, eye, sqrt, symbols, zeros


def same(a, b):
    if isinstance(a, Matrix):
        assert (a - b).applyfunc(expand).is_zero_matrix, (a, b)
    else:
        assert expand(a - b) == 0, (a, b)


source = Path(__file__).resolve().parents[3] / "sources/LLC_main.tex"
digest = sha256(source.read_bytes()).hexdigest()
assert digest == "97c470530a1965a7bb1fcf7dfa28e5c02dccf19d1879e459be54775af05032bb"
print("LLC_main.tex sha256", digest)
half = Rational(1, 2)
rt = sqrt(2)
e = Matrix([[0, 1], [-1, 0]])  # epsilon^ij, lower = -e
s = [eye(2), Matrix([[0, 1], [1, 0]]), -I * e, diag(1, -1)]
bar = [eye(2)] + [-m for m in s[1:]]
metric = [-1, 1, 1, 1]
C = diag(e, -e)
gamma = [
    -I * Matrix.vstack(zeros(2).row_join(a), b.row_join(zeros(2)))
    for a, b in zip(s, bar)
]
gamma5 = -I * gamma[0] * gamma[1] * gamma[2] * gamma[3]
same(gamma5, diag(1, 1, -1, -1))
for mu in range(4):
    same(-e * bar[mu], s[mu].T * e.T)
    for nu in range(4):
        same(
            gamma[mu] * gamma[nu] + gamma[nu] * gamma[mu],
            2 * int(mu == nu) * metric[mu] * eye(4),
        )

# LLC 1080. Dotted-first bars must be transposed in the row-major coordinate array.
x = Matrix(symbols("x0:4"))
jac = Matrix.hstack(*[m.T.reshape(4, 1) for m in [-I * eye(2), *bar[1:]]])
derivative = Matrix.hstack(*[m.reshape(4, 1) for m in [-I * eye(2), *s[1:]]])
same(derivative * jac.T, -2 * eye(4))
coords = (jac * x).reshape(2, 2)
same(-coords.det(), x.dot(x))
same(jac.det(), -4)
print(
    "A56 d/dx identity = -2 I4, norm^2 = x_E^2, det =",
    jac.det(),
    "volume =",
    2 * jac.det(),
)

# Weinberg (26.A.4), (26.1.18), (27.8.3-4).
# Extract the left coefficient of the first undotted component of alpha.
alpha = eye(4)[:, 0]
adj = alpha.T * C
same(adj, Matrix([[0, 1, 0, 0]]))
right = Matrix(symbols("bar_lambda_plus bar_lambda_minus"))
majorana = Matrix.vstack(Matrix(symbols("lambda_plus lambda_minus")), -right)
qv = sum(
    (I * (adj * metric[m] * gamma[m] * majorana)[0] * s[m] for m in range(4)),
    zeros(2),
)
same(qv[0, :].T, -2 * (-e) * right)
same(qv[1, :].T, zeros(2, 1))
D, F = symbols("D F")
field = zeros(4)
for m in range(4):
    for n in range(m + 1, 4):
        field[m, n] = symbols(f"f{m}{n}")
        field[n, m] = -field[m, n]
ql = -D * gamma5 * alpha
curvature = zeros(2)
projected = zeros(2)
wr = zeros(2)
for m in range(4):
    for n in range(4):
        term = half * field[m, n]
        ql -= I * term * gamma[m] * gamma[n] * alpha
        curvature += term * s[m] * e * s[n].T
        # Weinberg (27.2.12), theta_R = -bar_theta, bar_W = -epsilon_lower W_R.
        wr += term * e * (gamma[m] * gamma[n])[2:, 2:] * (-eye(2))
        projected += term * s[m].T * e * s[n]
same(curvature, curvature.T)
same(ql[:2, :], Matrix([-D + I * curvature[0, 1], I * curvature[1, 1]]))
same(ql[2:, :], zeros(2, 1))
psi = Matrix(symbols("psi_plus psi_minus"))
same(I * rt * (adj[:, :2] * psi)[0], I * rt * psi[1])
same(I * rt * F * alpha[0], I * rt * F)
print(
    "A55 literal Weinberg Q_-(V_+,lambda_+,phi,psi_+) = (-2 bar_lambda,-D+i f_+-,+i sqrt(2) psi_-,+i sqrt(2) F)"
)
print("A55 literal mismatch at phi. No matter phase conversion imposed.")

# Weinberg (26.3.19-22). Coefficients of bar_theta (left) and bar_theta^+ bar_theta^-.
theta_pair = (-eye(2)).T * e * (-eye(2))
same(theta_pair, (-e).T)
same(-(theta_pair[0, 1] - theta_pair[1, 0]), -2)
for m in range(4):
    # psi_R = -bar_psi. Compare the coefficients of d_mu bar_phi and d_mu bar_psi.
    same(-I * rt * gamma[m][2:, :2] * alpha[:2, :], -rt * e * s[m][1, :].T)
    same(I * rt * adj[:, :2] * gamma[m][:2, 2:] * (-eye(2)), -rt * s[m][1, :])
print("A57 literal Weinberg anti-matter expansion coefficients = (+sqrt(2),-1)")
print(
    "A57 literal free Q_-(bar_psi,bar_F) derivative coefficients = (-sqrt(2),-sqrt(2))"
)

# Field-strength component dictionary in the antichiral block.
same(e * (-eye(2)), -e)
same(e * (I * D * (-eye(2))), I * D * (-e))
same(wr, projected)
for m in range(4):
    same(-e * gamma[m][2:, :2], -I * s[m].T * e.T)
print("A59 W_R: bottom, D, six independent f_mu_nu and four derivative matrices agree")

# A60. Free components M_ij = partial_{+i} V_{-j} after setting V_+ = 0.
M = Matrix(2, 2, symbols("M0:4"))
trace = M[0, 1] - M[1, 0]
same(M - M.T, trace * e)
qD = I * half * trace
linear = I * qD * (-e) / 4 + (M + M.T) / 8
same(linear, M / 4)
same(linear, -half * half * (M * e.T) * (-e))
same(-I * e[1, 0] / 8, half * I / 4)
hessian = Matrix([[symbols("pp"), symbols("pm")], [symbols("pm"), symbols("mm")]])
same((e.T * hessian).trace(), 0)
same(-(half**2) / 4, -Rational(1, 16))
print("A60 w = (1/2) partial_+ c in all degrees, divergence coefficient = -1/16")

# A61. Independent right Euler derivative of (27.3.1), (27.1.27).
# For odd x, -delta_R [-x^T K d x/2] = -(K+K^T) d x/2.
basis = diag(1, 1, -1, -1)
for m in range(4):
    K = basis.T * C * gamma[m] * basis
    same((-half * (K + K.T))[1, 2:], I * s[m][0, :])
# The last psi in the Yukawa term changes sign under the odd right derivative.
same(-I * rt * (basis.T * C)[1, :2], Matrix([[I * rt, 0]]))
print(
    "A61 literal -delta_R S_phys/d lambda_- coefficients = (+i divergence,+i sqrt(2) g bar_phi t psi_+)"
)
print(
    "A61 literal Yukawa sign disagrees with LLC 1382. BV completion checked separately."
)
