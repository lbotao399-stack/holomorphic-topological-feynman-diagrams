"""Classical cohomology at spin five for GL(2) Chern--Simons forms.

The zero-level archive supplies the complete Cartan-weight-zero basis and the
zero-level differential. Its matrix is deformed by B_A -> k_AB d c^B and
checked column by column against Wick contraction with the full interaction.
Rank is computed over Q and checked on the transpose modulo a prime. The
complete pencil is transferred to zero-level cohomology over Q[t] and
certified by maximal minors. Run with Python, SymPy and python-flint.
The option --write replaces the certificate.
"""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import fmpq
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SOURCE = ROOT / "explore/taxonomy/higher-order-completion"
# Both engines live in the project, outside installable Python packages.
sys.path.insert(0, str(SOURCE))
from gl2_cohomology import Echelon, add_scaled, exact  # noqa: E402
from ht3d import Engine, padd  # noqa: E402
from theories import gl_basis, gl_theory  # noqa: E402

PRIME = 65521
RESULT = HERE.parent / "verification/level_comparison.json"


def trace_pairing(s1, s2):
    """k(E_ij,E_mn) in the ordered matrix-unit basis of lift_nonab.py."""
    return {
        (a, b): value
        for a, (i, j) in enumerate(gl_basis(2))
        for b, (m, n) in enumerate(gl_basis(2))
        if (value := s1 * (j == m and n == i) + s2 * (i == j and m == n))
    }


def wick_engine(form):
    theory = gl_theory(2, 1, 0)
    for (a, b), coefficient in form.items():
        sign, term = theory.A.canon((("c", a, 0), ("c", b, 1)))
        padd(theory.I, term, sign * coefficient / 2)
    theory.I_list = list(theory.I.items())
    return Engine(theory, kernels={})


def level_term(monomial, form, algebra):
    """The graded derivation sending the jet d^j B_A to k_AB d^(j+1)c^B."""
    polynomial = {}
    sign = 1
    for pos, letter in enumerate(monomial):
        name, a, jet = letter
        if name == "B":
            for b in range(4):
                coefficient = form.get((a, b))
                if not coefficient:
                    continue
                ordered = monomial[:pos] + (("c", b, jet + 1),) + monomial[pos + 1 :]
                canonical_sign, image = algebra.canon(ordered)
                if canonical_sign:
                    padd(polynomial, image, sign * canonical_sign * coefficient)
        if algebra.parity(letter):
            sign = -sign
    return polynomial


def transpose_rank_mod_prime(columns, target_size):
    """Use the rows of the matrix as vectors and eliminate modulo PRIME."""
    rows = [{} for _ in range(target_size)]
    for j, column in enumerate(columns):
        for i, q in column.items():
            residue = (int(q.p) * pow(int(q.q), -1, PRIME)) % PRIME
            if residue:
                rows[i][j] = residue
    pivots = {}
    for row in sorted(rows, key=len):
        while row:
            pivot = max(row)
            leading = row[pivot]
            if pivot not in pivots:
                inverse = pow(leading, -1, PRIME)
                pivots[pivot] = {j: (v * inverse) % PRIME for j, v in row.items()}
                break
            for j, v in pivots[pivot].items():
                value = (row.get(j, 0) - leading * v) % PRIME
                if value:
                    row[j] = value
                else:
                    row.pop(j, None)
    return len(pivots)


def level_cohomology(form, bases, classical):
    engine = wick_engine(form)
    matrices = {}
    ranks = {}
    for r, basis in sorted(bases.items()):
        target = {m: i for i, m in enumerate(bases.get(r + 4, []))}
        columns = []
        for m in basis:
            column = dict(classical[m])
            for n, q in level_term(m, form, engine.A).items():
                padd(column, n, exact(q))
            wick = {n: exact(q) for n, q in engine.Q0_mono(m).items()}
            if wick != column:
                raise ArithmeticError(f"Independent Wick column differs at {m}")
            columns.append({target[n]: q for n, q in column.items()})
        engine.cache0.clear()
        echelon = Echelon()
        for column in sorted(columns, key=len):
            echelon.insert(column)
        ranks[r] = echelon.rank()
        if transpose_rank_mod_prime(columns, len(target)) != ranks[r]:
            raise ArithmeticError(f"Transposed modular rank differs at Rw={r}")
        matrices[r] = columns
        print(f"Rw={r:2d} dimension={len(basis):4d} rank={ranks[r]:4d}", flush=True)

    for r, columns in matrices.items():
        following = matrices.get(r + 4, [])
        for column in columns:
            residual = {}
            for i, q in column.items():
                add_scaled(residual, following[i], q)
            if residual:
                raise ArithmeticError(
                    f"The classical differential squares to {residual}"
                )
    return {
        "outgoing_Q0_ranks": [ranks[r] for r in sorted(bases)],
        "cohomology_dimensions": [
            len(bases[r]) - ranks[r] - ranks.get(r - 4, 0) for r in sorted(bases)
        ],
        "exact_square_zero_columns": sum(map(len, bases.values())),
        "independent_full_interaction_columns": sum(map(len, bases.values())),
        "all_transposed_modular_ranks_match": True,
    }


class ZeroLevelSplitting:
    """Split each cochain as an incoming boundary, a representative, and a complement."""

    def __init__(self, raw):
        sectors = {(s["Rw"], s["antifields"]): s for s in raw["sectors"]}
        self.bases = {
            key: [tuple(map(tuple, m)) for m in s["basis"]]
            for key, s in sectors.items()
        }
        self.indices = {
            key: {m: i for i, m in enumerate(basis)}
            for key, basis in self.bases.items()
        }
        self.representatives = {
            key: [
                {tuple(map(tuple, m)): fmpq(q) for m, q in h["polynomial"]}
                for h in s["representatives"]
            ]
            for key, s in sectors.items()
        }
        self.columns = {
            key: [{i: fmpq(q) for i, q in col} for col in s["Q0_columns"]]
            for key, s in sectors.items()
        }
        pivot_sources = {}
        for key, columns in self.columns.items():
            span = Echelon()
            pivot_sources[key] = [
                j for j, column in enumerate(columns) if span.insert(column)[0]
            ]

        self.splittings = {}
        for (r, af), basis in self.bases.items():
            key, previous = (r, af), (r - 4, af)
            splitting = Echelon()
            labelled_basis = [
                (self.columns[previous][j], {("B", j): fmpq(1)})
                for j in pivot_sources.get(previous, [])
            ]
            for j, h in enumerate(self.representatives[key]):
                labelled_basis.append(
                    (
                        {self.indices[key][m]: q for m, q in h.items()},
                        {("H", j): fmpq(1)},
                    )
                )
            # On a complementary source the homotopy and cohomology projection vanish.
            labelled_basis.extend(({j: fmpq(1)}, {}) for j in pivot_sources[key])
            for vector, coordinates in labelled_basis:
                if not splitting.insert(vector, coordinates)[0]:
                    raise ArithmeticError(f"Dependent zero-level splitting at {key}")
            if splitting.rank() != len(basis):
                raise ArithmeticError(f"Incomplete zero-level splitting at {key}")
            self.splittings[key] = splitting

    def transfer(self, form):
        """Return the transferred differential and check the chain inclusion on every class."""
        algebra = gl_theory(2, 1, 0).A

        @lru_cache(maxsize=None)
        def delta_monomial(m):
            return {n: exact(q) for n, q in level_term(m, form, algebra).items()}

        def delta(polynomial):
            image = {}
            for m, q in polynomial.items():
                add_scaled(image, delta_monomial(m), q)
            return image

        inclusions, maps = {}, {}
        for (r, af), representatives in self.representatives.items():
            for j, representative in enumerate(representatives):
                correction = representative
                inclusion = {af: representative}
                transferred = {}
                for b in range(af - 1, -1, -1):
                    image = delta(correction)
                    if not image:
                        break
                    target = (r + 4, b)
                    coordinates = self.splittings[target].coordinates(
                        {self.indices[target][m]: q for m, q in image.items()}
                    )
                    transferred.update(
                        {
                            (r + 4, b, i): q
                            for (part, i), q in coordinates.items()
                            if part == "H"
                        }
                    )
                    correction = {
                        self.bases[r, b][i]: -q
                        for (part, i), q in coordinates.items()
                        if part == "B"
                    }
                    if not correction:
                        break
                    inclusion[b] = correction
                inclusions[r, af, j] = inclusion
                maps[r, af, j] = transferred

        for label, inclusion in inclusions.items():
            r = label[0]
            left, right = {}, {}
            for b, z in inclusion.items():
                add_scaled(left, delta(z), 1)
                for m, q in z.items():
                    column = self.columns[r, b][self.indices[r, b][m]]
                    for i, v in column.items():
                        padd(left, self.bases[r + 4, b][i], q * v)
            for target, q in maps[label].items():
                for z in inclusions[target].values():
                    add_scaled(right, z, q)
            if left != right:
                raise ArithmeticError(f"Transferred chain inclusion differs on {label}")
        return maps


def pivot_minor(matrix, modulus, variable):
    """Find a maximal minor over the field Q[t]/modulus for an irreducible modulus."""
    rows = [
        [
            sp.Poly(matrix[i, j], variable, domain=sp.QQ) % modulus
            for j in range(matrix.cols)
        ]
        for i in range(matrix.rows)
    ]
    row_labels = list(range(matrix.rows))
    pivot_columns = []
    for j in range(matrix.cols):
        k = len(pivot_columns)
        chosen = next((i for i in range(k, len(rows)) if not rows[i][j].is_zero), None)
        if chosen is None:
            continue
        rows[k], rows[chosen] = rows[chosen], rows[k]
        row_labels[k], row_labels[chosen] = row_labels[chosen], row_labels[k]
        inverse = sp.invert(rows[k][j], modulus)
        for i in range(k + 1, len(rows)):
            if not rows[i][j].is_zero:
                factor = rows[i][j] * inverse % modulus
                for column in range(j, matrix.cols):
                    rows[i][column] = (
                        rows[i][column] - factor * rows[k][column]
                    ) % modulus
        pivot_columns.append(j)
    return row_labels[: len(pivot_columns)], pivot_columns


def minor_certificate(matrix, variable, rank):
    """Certify the upper rank by a polynomial identity and the lower rank by a Bezout identity."""
    minors, weights = [], []

    def evaluate_minor(modulus):
        rows, columns = pivot_minor(matrix, modulus, variable)
        if len(rows) != rank:
            raise ArithmeticError(f"Rank drops modulo {modulus.as_expr()}")
        block = matrix.extract(rows, columns)
        determinant = sp.Poly(block.det(), variable, domain=sp.QQ)
        minors.append(
            {
                "rows": rows,
                "columns": columns,
                "determinant": str(determinant.as_expr()),
            }
        )
        return rows, columns, block, determinant

    rows, columns, block, first = evaluate_minor(
        sp.Poly(variable, variable, domain=sp.QQ)
    )
    residual = (
        first.as_expr() * matrix
        - matrix[:, columns] * block.adjugate() * matrix[rows, :]
    )
    if not residual.applyfunc(sp.expand).is_zero_matrix:
        raise ArithmeticError("The proposed upper-rank identity fails.")
    divisor = first.monic()
    weights.append(1 / first.LC())
    for factor, _ in divisor.factor_list()[1]:
        if not (divisor % factor).is_zero:
            continue
        _, _, _, other = evaluate_minor(factor)
        a, b, divisor = sp.gcdex(divisor, other)
        weights = [sp.expand(a.as_expr() * q) for q in weights] + [b.as_expr()]
    if divisor.degree() != 0:
        raise ArithmeticError("Maximal minors have a common zero.")
    value = sum(
        q * sp.sympify(m["determinant"]) for q, m in zip(weights, minors, strict=True)
    )
    if sp.expand(value) != 1:
        raise ArithmeticError("Maximal-minor Bezout identity differs from one.")
    for minor, q in zip(minors, weights, strict=True):
        minor["bezout_multiplier"] = str(q)
    return minors


def pencil_certificate(raw):
    """Compute the characteristic-zero rank of the entire level pencil."""
    splitting = ZeroLevelSplitting(raw)
    by_degree = defaultdict(list)
    for (r, af), representatives in sorted(splitting.representatives.items()):
        by_degree[r].extend((r, af, i) for i in range(len(representatives)))
    max_af = max(af for labels in by_degree.values() for _, af, _ in labels)
    nodes = range(max_af + 1)
    t = sp.symbols("t")
    weights = [sp.prod((t - j) / (i - j) for j in nodes if j != i) for i in nodes]
    samples = []
    for i in nodes:
        samples.append(splitting.transfer(trace_pairing(Fraction(1), Fraction(i))))
        print(f"All chain inclusions checked at s1=1, s2={i}", flush=True)

    matrices = {}
    for r, sources in sorted(by_degree.items()):
        targets = by_degree.get(r + 4, [])

        def coefficient(i, j):
            # Each CS insertion lowers antifield number by one and is affine in t.
            raw_values = [result[sources[j]].get(targets[i], 0) for result in samples]
            polynomial = sp.expand(
                sum(w * sp.Rational(str(q)) for w, q in zip(weights, raw_values))
            )
            if polynomial and sp.degree(polynomial, t) > sources[j][1] - targets[i][1]:
                raise ArithmeticError(f"Antifield degree bound fails at {(r, i, j)}")
            return polynomial

        matrices[r] = sp.Matrix(len(targets), len(sources), coefficient)

    degrees = []
    for r, matrix in sorted(matrices.items()):
        if (
            r + 4 in matrices
            and not (matrices[r + 4] * matrix).applyfunc(sp.expand).is_zero_matrix
        ):
            raise ArithmeticError(
                f"Transferred differential fails to square to zero at Rw={r}"
            )
        if not matrix.rows or not matrix.cols:
            continue
        diagonal = smith_normal_form(matrix, domain=sp.QQ[t]).diagonal()
        invariants = [sp.Poly(p, t).monic().as_expr() for p in diagonal if p]
        if any(p != 1 for p in invariants):
            raise ArithmeticError(
                "A nonunit Smith invariant requires separate rank strata."
            )
        entries = [
            [i, j, str(matrix[i, j])]
            for i in range(matrix.rows)
            for j in range(matrix.cols)
            if matrix[i, j]
        ]
        degrees.append(
            {
                "Rw": r,
                "matrix_shape": [matrix.rows, matrix.cols],
                "nonzero_entries_row_column_polynomial": entries,
                "nonzero_monic_Smith_factors": [1] * len(invariants),
                "maximal_minor_certificates": minor_certificate(
                    matrix, t, len(invariants)
                )
                if invariants
                else [],
            }
        )
    return {
        "chart": "s1=1, t=s2/s1 after rescaling the nonzero level",
        "cohomology_basis_by_Rw": {
            str(r): [[af, i] for _, af, i in labels]
            for r, labels in sorted(by_degree.items())
        },
        "representative_index_origin": "zero-based index in the (Rw, antifields) source-archive sector",
        "transfer_interpolation_nodes": list(nodes),
        "maximum_antifield_drop": max_af,
        "complete_chain_inclusions_checked": len(samples)
        * sum(map(len, by_degree.values())),
        "transferred_polynomial_square_zero": True,
        "upper_rank_test": "det(B) M = M[:,J] adj(B) M[I,:] for the first listed minor B=M[I,J]",
        "lower_rank_test": "sum of listed maximal minors times their Bezout multipliers equals 1",
        "differentials": degrees,
    }


def certificate():
    path = SOURCE / "gl2_jw20.json"
    digest = sha256(path.read_bytes()).hexdigest()
    audit = json.loads((SOURCE / "gl2_jw20_verification.json").read_text())
    if audit["result"] != "passed" or audit["certificate_sha256"] != digest:
        raise ValueError(
            "The zero-level archive differs from the independently verified one."
        )
    raw = json.loads(path.read_text())
    if (raw["Jw"], raw["r"], raw["CS"], raw["W"], raw["cartan_weight"]) != (
        20,
        "1/2",
        "0",
        "0",
        [0, 0],
    ):
        raise ValueError("Unexpected spin, sector, or theory.")
    sectors = {(s["Rw"], s["antifields"]): s for s in raw["sectors"]}
    graded = {
        key: [tuple(map(tuple, m)) for m in s["basis"]] for key, s in sectors.items()
    }
    bases = defaultdict(list)
    classical = {}
    cohomology = defaultdict(int)
    lifted = defaultdict(int)
    for (r, af), sector in sorted(sectors.items()):
        block = graded[r, af]
        bases[r].extend(block)
        target = graded.get((r + 4, af), [])
        for m, column in zip(block, sector["Q0_columns"], strict=True):
            classical[m] = {target[i]: fmpq(q) for i, q in column}
        cohomology[r] += sector["cohomology_dimension"]
        lifted[r] += sector["d2_rank"]
    if (
        sum(map(len, bases.values())) != len(classical)
        or len(classical) != audit["complete_cochain_basis"]
    ):
        raise ValueError("The combined cochain basis is incomplete.")
    e3 = [cohomology[r] - lifted[r] - lifted[r - 4] for r in sorted(bases)]
    pencil = pencil_certificate(raw)
    comparisons = {}
    level_forms = [(1, Fraction(-1, 2)), (1, 1), (Fraction(1, 2), 0), (0, 1)]
    for s1, s2 in level_forms:
        s1, s2 = Fraction(s1), Fraction(s2)
        print(f"k = {s1} tr(XY) + {s2} tr(X)tr(Y)", flush=True)
        result = level_cohomology(trace_pairing(s1, s2), bases, classical)
        result["equals_zero_level_E3_by_degree"] = result["cohomology_dimensions"] == e3
        comparisons[f"s1={s1},s2={s2}"] = result
    return {
        "theory": "GL(2) + one fundamental, r=1/2, W=0",
        "Jw": raw["Jw"],
        "Cartan_weight": raw["cartan_weight"],
        "Rw": sorted(bases),
        "cochain_dimensions": [len(bases[r]) for r in sorted(bases)],
        "zero_level_classical_dimensions": [cohomology[r] for r in sorted(bases)],
        "zero_level_outgoing_d2_ranks": [lifted[r] for r in sorted(bases)],
        "zero_level_E3": e3,
        "source_archive_sha256": digest,
        "independent_rank_check_prime": PRIME,
        "level_form": "s1 tr_F(XY) + s2 tr_F(X)tr_F(Y)",
        "nonzero_levels": comparisons,
        "polynomial_pencil": pencil,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="replace the result after verification"
    )
    args = parser.parse_args()
    result = certificate()
    if args.write:
        RESULT.write_text(json.dumps(result, indent=2) + "\n")
    elif json.loads(RESULT.read_text()) != result:
        raise ValueError("The recomputed results differ from the stored comparison.")
    print("Spin-five comparison verified.", flush=True)
