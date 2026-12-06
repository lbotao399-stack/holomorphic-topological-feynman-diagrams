"""Spin-five cohomology using the constant-GL(2) invariants of horizontal jets.

Compute the simultaneous matrix-unit invariants directly. Check every classical
and two-loop column on the resulting relative complex. Multiplication by the
closed constant-ghost exterior generators compares all Chern--Simons forms to
the separately certified absolute pencil, with the antifield filtration.
Use Python, SymPy and python-flint. Pass --write to replace the certificate.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

import level_comparison as level
from flint import fmpq
from gl2_cohomology import Complex, Echelon, add_scaled, exact
from ht3d import Engine, padd
from theories import gl_theory
from verify_cohomology import FullOperator

HERE = Path(__file__).resolve().parent
RESULT = HERE.parent / "verification/relative_complex.json"
ONE = fmpq(1)


def combine(columns, coordinates):
    polynomial = {}
    for index, value in coordinates.items():
        add_scaled(polynomial, columns[index], value)
    return polynomial


def monomial(raw):
    return tuple(map(tuple, raw))


def horizontal(m):
    return all(name != "c" or jet for name, _, jet in m)


def contraction(terms, algebra):
    """Return all four contractions with a constant ghost as a single sparse column."""
    out = {}
    for m, q in terms.items():
        sign = 1
        for pos, letter in enumerate(m):
            if letter[0] == "c" and letter[2] == 0:
                padd(out, (letter[1], m[:pos] + m[pos + 1 :]), sign * q)
            if algebra.parity(letter):
                sign = -sign
    return out


@cache
def generator_action(x, letter):
    """Constant matrix unit E_uv on one adjoint, coadjoint, vector or covector jet."""
    u, v = divmod(x, 2)
    name, colour, jet = letter
    terms = []
    if name in ("c", "B"):
        i, j = divmod(colour, 2)
        if name == "c":
            if i == u:
                terms.append((1, 2 * v + j))
            if j == v:
                terms.append((-1, 2 * i + u))
        else:
            if j == u:
                terms.append((1, 2 * i + v))
            if i == v:
                terms.append((-1, 2 * u + j))
    elif name == "p0" and colour == u:
        terms.append((1, v))
    elif name == "s0" and colour == v:
        terms.append((-1, u))
    return [(q, (name, i, jet)) for q, i in terms]


def lie_actions(m, algebra):
    out = {}
    for pos, letter in enumerate(m):
        for x in range(4):
            for q, replacement in generator_action(x, letter):
                sign, target = algebra.canon(m[:pos] + (replacement,) + m[pos + 1 :])
                if sign:
                    padd(out, (x, target), sign * q)
    return out


def echelon_kernel(columns):
    echelon = Echelon()
    kernel = []
    for i, col in enumerate(columns):
        independent, relation = echelon.insert(col, {i: ONE})
        if not independent:
            kernel.append(relation)
    return kernel, echelon.rank()


def vector_rank(columns):
    span = Echelon()
    for col in columns:
        span.insert(col)
    return span.rank()


def read_absolute():
    path = level.SOURCE / "gl2_jw20.json"
    digest = sha256(path.read_bytes()).hexdigest()
    verified = json.loads((level.SOURCE / "gl2_jw20_verification.json").read_text())
    if verified["result"] != "passed" or verified["certificate_sha256"] != digest:
        raise ValueError("The absolute archive differs from the checked certificate.")
    data = json.loads(path.read_text())
    sectors = {(s["Rw"], s["antifields"]): s for s in data["sectors"]}
    bases = {key: [monomial(m) for m in s["basis"]] for key, s in sectors.items()}
    classical = {}
    for (r, af), sector in sectors.items():
        following = bases.get((r + 4, af), [])
        for m, col in zip(bases[r, af], sector["Q0_columns"], strict=True):
            classical[m] = {following[i]: fmpq(q) for i, q in col}
    return digest, sectors, bases, classical


def relative_basis(bases, classical, algebra):
    relative, coordinates = {}, {}
    horizontal_counts = {}
    for key, all_monomials in sorted(bases.items()):
        candidates = [m for m in all_monomials if horizontal(m)]
        horizontal_counts[key] = len(candidates)
        columns = []
        for m in candidates:
            column = lie_actions(m, algebra)
            if contraction(classical[m], algebra) != column:
                raise ArithmeticError(f"Cartan formula differs on {m}")
            columns.append(column)
        kernel, rank = echelon_kernel(columns)
        if rank + len(kernel) != len(candidates):
            raise ArithmeticError("Invariant dimension mismatch.")
        relative[key] = [
            {candidates[j]: q for j, q in coeff.items()} for coeff in kernel
        ]
        span = Echelon()
        for j, polynomial in enumerate(relative[key]):
            if not span.insert(polynomial, {j: ONE})[0]:
                raise ArithmeticError("Dependent invariant vectors.")
        coordinates[key] = span
    return relative, coordinates, horizontal_counts


def map_coordinates(spans, key, polynomial):
    if not polynomial:
        return {}
    if not all(horizontal(m) for m in polynomial):
        raise ArithmeticError(
            f"Undifferentiated ghost in a proposed relative map to {key}."
        )
    return spans[key].coordinates(polynomial)


def classical_cohomology(relative, columns):
    cycles, ranks = {}, {}
    for key, block in columns.items():
        cycles[key], ranks[key] = echelon_kernel(block)
    representatives, quotient = {}, {}
    for (r, af), kernel in cycles.items():
        key = (r, af)
        span = Echelon()
        for col in columns.get((r - 4, af), []):
            span.insert(col, {})
        representatives[key] = []
        for cycle in kernel:
            j = len(representatives[key])
            independent, _ = span.insert(cycle, {j: ONE})
            if independent:
                representatives[key].append(cycle)
        dimension = len(relative[key]) - ranks[key] - ranks.get((r - 4, af), 0)
        if dimension != len(representatives[key]):
            raise ArithmeticError("Classical quotient dimension differs.")
        quotient[key] = span
    return representatives, quotient, ranks


def relative_maps(relative, spans, absolute_d, model):
    wick = FullOperator(model)
    classical, quantum = {}, {}
    for (r, af), basis in relative.items():
        key = (r, af)
        classical[key] = []
        quantum[key] = []
        for p in basis:
            classical[key].append(
                map_coordinates(spans, (r + 4, af), combine(absolute_d, p))
            )
            quantum[key].append(map_coordinates(spans, (r + 4, af - 2), wick.q2(p)))
    commuting = 0
    for (r, af), block in classical.items():
        for i, col in enumerate(block):
            if combine(classical.get((r + 4, af), []), col):
                raise ArithmeticError(
                    "Relative classical differential fails to square to zero."
                )
            first = combine(classical.get((r + 4, af - 2), []), quantum[r, af][i])
            second = combine(quantum.get((r + 4, af), []), col)
            if first or second:
                commuting += 1
            add_scaled(first, second, 1)
            if first:
                raise ArithmeticError(
                    f"The relative two-loop map fails descent in {(r, af)}"
                )
    return classical, quantum, commuting


def induced_two_loop(reps, quotient, quantum):
    induced = {}
    for (r, af), cycles in reps.items():
        induced[r, af] = []
        for x in cycles:
            image = combine(quantum[r, af], x)
            out = quotient[r + 4, af - 2].coordinates(image) if image else {}
            induced[r, af].append(out)
    for (r, af), block in induced.items():
        for col in block:
            if combine(induced.get((r + 4, af - 2), []), col):
                raise ArithmeticError(
                    "The induced relative two-loop map fails to square to zero."
                )
    return induced


def ghost_products(algebra):
    """Closed constant-ghost forms 1, tr(c), tr(c^3), tr(c)tr(c^3)."""
    one = {(): ONE}
    trace = {(("c", i, 0),): ONE for i in (0, 3)}
    cubic = {}
    for i in range(2):
        for j in range(2):
            for k in range(2):
                sig, term = algebra.canon(
                    tuple(("c", q, 0) for q in (2 * i + j, 2 * j + k, 2 * k + i))
                )
                if sig:
                    padd(cubic, term, sig * ONE)
    return (one, trace, cubic, multiply(trace, cubic, algebra))


def multiply(left, right, algebra):
    out = {}
    for m, q in left.items():
        for n, v in right.items():
            sign, target = algebra.canon(m + n)
            if sign:
                padd(out, target, sign * q * v)
    return out


def compare_absolute(sectors, bases, relative, reps, algebra):
    # The zero-level isomorphism is checked separately at each antifield degree:
    # it is the associated graded map for every invariant CS deformation.
    products = defaultdict(list)
    ghosts = ghost_products(algebra)
    ghost_engine = Engine(gl_theory(2, 1, 0), kernels={})
    for w in ghosts:
        if not w or combine(
            {m: {n: exact(q) for n, q in ghost_engine.Q0_mono(m).items()} for m in w}, w
        ):
            raise ArithmeticError("Constant ghost cocycle control failed.")
    for (r, af), vectors in reps.items():
        for x in vectors:
            p = combine(relative[r, af], x)
            for dr, w in zip((0, 4, 12, 16), ghosts, strict=True):
                products[r + dr, af].append(multiply(w, p, algebra))
    if set(products) - set(bases):
        raise ArithmeticError("Ghost product leaves the absolute space.")
    checked = 0
    for (r, af), b in bases.items():
        span = Echelon()
        for col in sectors.get((r - 4, af), {}).get("Q0_columns", []):
            span.insert({i: fmpq(q) for i, q in col})
        index = {m: i for i, m in enumerate(b)}
        for p in products[r, af]:
            if not span.insert({index[m]: q for m, q in p.items()})[0]:
                raise ArithmeticError(
                    "A ghost product failed independence modulo absolute boundaries."
                )
            checked += 1
        if len(products[r, af]) != sectors[r, af]["cohomology_dimension"]:
            raise ArithmeticError(
                "The relative ghost products fail to span the absolute cohomology."
            )
    return checked


def cs_components(relative, spans, model):
    changes = []
    for s1, s2 in ((1, 0), (0, 1)):
        form = level.trace_pairing(Fraction(s1), Fraction(s2))
        shift = {}
        for (r, af), basis in relative.items():
            shift[r, af] = []
            for p in basis:
                image = {}
                for m, c in p.items():
                    add_scaled(
                        image,
                        {
                            n: exact(q)
                            for n, q in level.level_term(m, form, model.algebra).items()
                        },
                        c,
                    )
                shift[r, af].append(map_coordinates(spans, (r + 4, af - 1), image))
        changes.append(shift)
    return changes


def cs_controls(relative, classical, quantum, changes):
    dims, first = Counter(), {}
    for (r, af), b in relative.items():
        first[r, af] = dims[r]
        dims[r] += len(b)

    def shift_column(col, key, factor, out):
        if col:
            offset = first[key]
            add_scaled(out, {i + offset: c for i, c in col.items()}, factor)

    reports = {}
    for s1, s2 in ((Fraction(1, 2), 0), (0, 1), (1, Fraction(-1, 2)), (1, 1)):
        mats = defaultdict(list)
        q2s = defaultdict(list)
        for (r, af), basis in relative.items():
            for j in range(len(basis)):
                out, two = {}, {}
                shift_column(classical[r, af][j], (r + 4, af), 1, out)
                for coeff, change in zip((s1, s2), changes, strict=True):
                    shift_column(change[r, af][j], (r + 4, af - 1), exact(coeff), out)
                shift_column(quantum[r, af][j], (r + 4, af - 2), 1, two)
                mats[r].append(out)
                q2s[r].append(two)
        ranks = {r: vector_rank(mats[r]) for r in dims}
        for r in dims:
            for d, q in zip(mats[r], q2s[r], strict=True):
                if combine(mats.get(r + 4, []), d):
                    raise ArithmeticError(
                        "Deformed relative differential fails to square to zero."
                    )
                comm = combine(mats.get(r + 4, []), q)
                add_scaled(comm, combine(q2s.get(r + 4, []), d), 1)
                if comm:
                    raise ArithmeticError("Deformed relative two-loop descent fails.")
        reports[f"s1={s1},s2={s2}"] = {
            "outgoing_Q0_ranks": [ranks[r] for r in sorted(dims)],
            "cohomology_dimensions": [
                dims[r] - ranks[r] - ranks.get(r - 4, 0) for r in sorted(dims)
            ],
        }
    return reports


def relative_pencil(digest, levels):
    """Divide the absolute Poincare polynomial by the checked exterior factor."""
    absolute = json.loads(level.RESULT.read_text())
    if absolute["source_archive_sha256"] != digest:
        raise ValueError("The absolute pencil uses a different zero-level complex.")
    degrees = absolute["Rw"]
    ranks = {
        m["Rw"]: len(m["nonzero_monic_Smith_factors"])
        for m in absolute["polynomial_pencil"]["differentials"]
    }
    classical = absolute["zero_level_classical_dimensions"]
    chart_dimensions = [
        h - ranks.get(r, 0) - ranks.get(r - 4, 0)
        for r, h in zip(degrees, classical, strict=True)
    ]
    infinity = absolute["nonzero_levels"]["s1=0,s2=1"]["cohomology_dimensions"]
    if chart_dimensions != infinity:
        raise ArithmeticError("The two charts give different absolute dimensions.")
    relative = {}
    for r, h in zip(degrees, chart_dimensions, strict=True):
        relative[r] = h - sum(relative.get(r - offset, 0) for offset in (4, 12, 16))
    if any(relative.get(r, 0) for r in degrees if r + 16 > max(degrees)):
        raise ArithmeticError(
            "The absolute polynomial is not divisible by the exterior factor."
        )
    dimensions = [relative[r] for r in degrees]
    if any(s["cohomology_dimensions"] != dimensions for s in levels.values()):
        raise ArithmeticError(
            "Direct relative cohomology disagrees with the filtered comparison."
        )
    return dimensions


def certificate():
    digest, sectors, bases, absolute_d = read_absolute()
    model = Complex(20)
    relative, spans, counts = relative_basis(bases, absolute_d, model.algebra)
    print(
        "Independent constant gauge action checked on horizontal monomials:",
        sum(counts.values()),
        flush=True,
    )
    print(
        "Relative invariant basis size:", sum(map(len, relative.values())), flush=True
    )
    classical, quantum, nonzero = relative_maps(relative, spans, absolute_d, model)
    reps, quotient, ranks = classical_cohomology(relative, classical)
    induced = induced_two_loop(reps, quotient, quantum)
    print(
        "Nonzero relative cohomology sectors (Rw, af, H, rank d2)",
        [
            (r, a, len(h), vector_rank(induced[r, a]))
            for (r, a), h in sorted(reps.items())
            if h
        ],
        flush=True,
    )
    polys = compare_absolute(sectors, bases, relative, reps, model.algebra)
    print("Absolute ghost-product classical classes checked:", polys, flush=True)
    nonzero_levels = cs_controls(
        relative, classical, quantum, cs_components(relative, spans, model)
    )
    rows = defaultdict(lambda: Counter())
    for key, basis in relative.items():
        r, af = key
        row = rows[r]
        row["horizontal"] += counts[key]
        row["invariant"] += len(basis)
        row["Q0_rank"] += ranks[key]
        row["H0"] += len(reps[key])
        row["d2_rank"] += vector_rank(induced[key])
    for r, row in sorted(rows.items()):
        row["E3"] = row["H0"] - row["d2_rank"] - rows.get(r - 4, {}).get("d2_rank", 0)
    nonzero_dimensions = relative_pencil(digest, nonzero_levels)
    matrix_blocks = []
    for (r, af), columns in sorted(induced.items()):
        if columns:
            matrix_blocks.append(
                {
                    "Rw": r,
                    "antifields": af,
                    "source_dimension": len(columns),
                    "target_dimension": len(reps.get((r + 4, af - 2), [])),
                    "E3_dimension": len(columns)
                    - vector_rank(columns)
                    - vector_rank(induced.get((r - 4, af + 2), [])),
                    "d2_columns": [
                        [[i, str(c)] for i, c in sorted(col.items())] for col in columns
                    ],
                }
            )
    return {
        "theory": "GL(2) + one fundamental, r=1/2, W=0",
        "Jw": 20,
        "source_archive_sha256": digest,
        "relative_condition": "all four constant ghost contractions and all four constant matrix-unit Lie actions vanish",
        "degrees": [{"Rw": r, **dict(row)} for r, row in sorted(rows.items())],
        "relative_two_loop_on_classical_cohomology": matrix_blocks,
        "direct_Cartan_action_identity_horizontal_columns": sum(counts.values()),
        "complete_relative_cochains_Q0_and_Q2_checked": sum(
            map(len, relative.values())
        ),
        "nonzero_relative_commutator_compositions_cancelled": nonzero,
        "relative_d2_square_zero": True,
        "associated_graded_absolute_classical_products_checked": polys,
        "absolute_ghost_factors": [0, 1, 3, 4],
        "nonzero_level_full_relative_controls": nonzero_levels,
        "all_nonzero_invariant_forms_cohomology": nonzero_dimensions,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="replace the checked certificate"
    )
    args = parser.parse_args()
    result = certificate()
    if args.write:
        RESULT.write_text(json.dumps(result, indent=2) + "\n")
    elif json.loads(RESULT.read_text()) != result:
        raise ValueError(
            "The recomputed relative cohomology differs from its certificate."
        )
    print(result["degrees"], flush=True)
