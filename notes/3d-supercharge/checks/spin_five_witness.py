"""Verify the two spin-five product representatives in GL(2) with one fundamental.

The two-loop action is recomputed by selecting all two- and three-letter
Wick contractions. The saved rational jet complex supplies a second calculation
in cohomology coordinates and explicit classical preimages for the equalities.
"""

import argparse
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

PAPER = Path(__file__).resolve().parents[1]
COMPLETION = PAPER.parents[1] / "explore/taxonomy/higher-order-completion"
sys.path.insert(0, str(COMPLETION))

from flint import fmpq_mat  # noqa: E402
from gl2_cohomology import Complex, Echelon, add_scaled, exact  # noqa: E402
from ht3d import padd, pmul, pscale, psum  # noqa: E402
from verify_cohomology import FullOperator, polynomial  # noqa: E402

CERTIFICATE = COMPLETION / "gl2_jw20.json"
RESULT = PAPER / "verification/spin_five_witness.json"


def ghost(i, j, order=0):
    return ("c", 2 * i + j, order)


def field(i, j, order=0):
    # tr(B E_ji) is the (i,j) entry of the trace-paired matrix B.
    return ("B", 2 * j + i, order)


def expressions(algebra):
    def expand(words):
        out = {}
        for word in words:
            sign, monomial = algebra.canon(word)
            if sign:
                padd(out, monomial, Fraction(sign))
        return out

    labels = range(2)
    tr_c = expand((ghost(i, i),) for i in labels)
    tr_dc = expand((ghost(i, i, 1),) for i in labels)
    tr_ddc = expand((ghost(i, i, 2),) for i in labels)
    tr_cubed = expand(
        (ghost(i, j), ghost(j, k), ghost(k, i)) for i, j, k in product(labels, repeat=3)
    )

    def phi(i, order=0):
        return ("p0", i, order)

    def psi(i):
        return ("s0", i, 0)

    spin_two = psum(
        pscale(
            expand((field(i, j), ghost(j, i, 1)) for i, j in product(labels, repeat=2)),
            -1,
        ),
        expand((psi(i), phi(i, 1)) for i in labels),
    )
    half = Fraction(1, 2)
    spin_three = psum(
        pscale(
            expand(
                (field(i, j), field(j, k), ghost(k, i, 1))
                for i, j, k in product(labels, repeat=3)
            ),
            -half,
        ),
        expand((psi(i), field(i, j), phi(j, 1)) for i, j in product(labels, repeat=2)),
        pscale(
            expand(
                (psi(i), field(i, j, 1), phi(j)) for i, j in product(labels, repeat=2)
            ),
            half,
        ),
        pscale(
            expand(
                (field(j, j, 1), psi(i), phi(i)) for i, j in product(labels, repeat=2)
            ),
            -half,
        ),
    )
    return tr_c, tr_dc, tr_ddc, tr_cubed, spin_two, spin_three


def diagonal(vector):
    """Restriction to two commuting diagonal gauge jets with zero matter."""
    return {
        word: value
        for word, value in vector.items()
        if all(name in ("B", "c") and label in (0, 3) for name, label, _ in word)
    }


def coordinates(items):
    return [[i, str(value)] for i, value in sorted(items.items())]


class Sector:
    def __init__(self, sectors, r_weight, antifields, boundary_witnesses=True):
        self.source = sectors.get(
            (r_weight - 4, antifields), {"basis": [], "Q0_columns": []}
        )
        target = sectors.get(
            (r_weight, antifields), {"basis": [], "representatives": []}
        )
        self.basis = [tuple(map(tuple, word)) for word in target["basis"]]
        self.index = {m: i for i, m in enumerate(self.basis)}
        self.space = Echelon()
        for j, entries in enumerate(self.source["Q0_columns"]):
            column = {i: exact(c) for i, c in entries}
            self.space.insert(
                column, {("boundary", j): exact(1)} if boundary_witnesses else {}
            )
        for j, record in enumerate(target["representatives"]):
            rep = {
                self.index[m]: c for m, c in polynomial(record["polynomial"]).items()
            }
            independent, _ = self.space.insert(rep, {("cohomology", j): exact(1)})
            assert independent

    def decompose(self, vector):
        coeffs = self.space.coordinates(
            {self.index[m]: exact(c) for m, c in vector.items()}
        )
        return tuple(
            {i: c for (kind, i), c in coeffs.items() if kind == label}
            for label in ("cohomology", "boundary")
        )


class ConstantGaugeAction:
    """Infinitesimal matrix-unit actions on positive ghost jets and matter."""

    def __init__(self, algebra):
        self.algebra = algebra

    @staticmethod
    @cache
    def on_letter(letter, i, j):
        name, index, order = letter
        terms = {}
        if name in ("B", "c"):
            row, col = divmod(index, 2)
            if name == "B":
                row, col = col, row
            entry = field if name == "B" else ghost
            if row == i:
                padd(terms, entry(j, col, order), 1)
            if col == j:
                padd(terms, entry(row, i, order), -1)
        elif name == "p0" and index == i:
            terms[("p0", j, order)] = 1
        elif name == "s0" and index == j:
            terms[("s0", i, order)] = -1
        return terms

    @cache
    def on_word(self, monomial, i, j):
        result = {}
        for k, letter in enumerate(monomial):
            for new, c in self.on_letter(letter, i, j).items():
                sign, target = self.algebra.canon(
                    monomial[:k] + (new,) + monomial[k + 1 :]
                )
                if sign:
                    padd(result, target, sign * c)
        return result

    def apply(self, vector, i, j):
        result = {}
        for m, c in vector.items():
            add_scaled(result, self.on_word(m, i, j), c)
        return result

    @staticmethod
    def horizontal(vector):
        return {m: c for m, c in vector.items() if all(n != "c" or d for n, _, d in m)}

    def relative_projection(self, vector):
        result = self.horizontal(vector)
        # Neutral horizontal words have integral sl2 spin <= J = 5.
        # On their weight-zero component, L_E L_F has eigenvalue j(j+1).
        for spin in range(1, 6):
            casimir = self.apply(self.apply(result, 1, 0), 0, 1)
            if not casimir:
                break
            add_scaled(result, casimir, -exact(1) / (spin * (spin + 1)))
        assert not self.apply(result, 0, 1) and not self.apply(result, 1, 0)
        return result


def exterior_module(sectors, jets, action, tr_c, tr_cubed):
    """Determine both ghost multiplications on the complete classical cohomology."""
    basis = [
        (r, af, j)
        for (r, af), sector in sorted(sectors.items())
        for j in range(len(sector["representatives"]))
    ]
    d2 = {
        (r, af, j): {
            (r + 4, af - 2, i): exact(value)
            for i, value in sectors[r, af]["representatives"][j][
                "cohomology_coordinates"
            ]
        }
        for r, af, j in basis
    }
    # Both left multiplications are computed from jet products before taking
    # cohomology coordinates. Share one elimination for each target.
    maps = {4: {}, 12: {}}
    targets = sorted({(r + shift, af) for r, af, _ in basis for shift in maps})
    for target_weight, af in targets:
        sector = Sector(sectors, target_weight, af, boundary_witnesses=False)
        for shift, ghost_class in ((4, tr_c), (12, tr_cubed)):
            source = sectors.get((target_weight - shift, af), {})
            for j, rep in enumerate(source.get("representatives", [])):
                input_poly = {
                    m: Fraction(str(c))
                    for m, c in polynomial(rep["polynomial"]).items()
                }
                product_poly = pmul(jets.algebra, ghost_class, input_poly)
                coeffs, _ = sector.decompose(product_poly)
                maps[shift][(target_weight - shift, af, j)] = {
                    (target_weight, af, i): c for i, c in coeffs.items()
                }
    left_linear, left_cubic = maps[4], maps[12]

    def apply(columns, vector):
        out = {}
        for k, c in vector.items():
            add_scaled(out, columns[k], c)
        return out

    def anticommutes(left, right, k):
        residual = apply(left, right[k])
        add_scaled(residual, apply(right, left[k]), exact(1))
        return not residual

    for k in basis:
        assert not apply(left_linear, left_linear[k])
        assert not apply(left_cubic, left_cubic[k])
        assert anticommutes(left_linear, left_cubic, k)
        assert anticommutes(d2, left_linear, k) and anticommutes(d2, left_cubic, k)

    # Lift a basis of H/(tr(c) H + tr(c^3) H) from the saved homogeneous basis.
    quotient = Echelon()
    for multiplication in (left_linear, left_cubic):
        for column in multiplication.values():
            quotient.insert(column)
    generators = []
    for k in basis:
        if quotient.insert({k: exact(1)})[0]:
            generators.append(k)

    exterior_basis, columns = Echelon(), []
    for j, k in enumerate(generators):
        products = (
            {k: exact(1)},
            left_linear[k],
            left_cubic[k],
            apply(left_linear, left_cubic[k]),
        )
        for mask, column in enumerate(products):
            assert exterior_basis.insert(column, {(j, mask): exact(1)})[0]
            columns.append(column)
    assert len(columns) == exterior_basis.rank() == len(basis) == 64
    determinant = fmpq_mat(
        [[column.get(k, 0) for column in columns] for k in basis]
    ).det()
    assert determinant

    # These actual lifts span a d2-stable 16-dimensional subspace.
    reduced = []
    ranks = {4: Echelon(), 8: Echelon(), 12: Echelon()}
    for k in generators:
        reduced_column = exterior_basis.coordinates(d2[k])
        assert all(mask == 0 for _, mask in reduced_column)
        column = {j: c for (j, _), c in reduced_column.items()}
        ranks[k[0]].insert(column)
        reduced.append(coordinates(column))
    dimensions = [sum(k[0] == r for k in generators) for r in ranks]
    assert dimensions == [5, 10, 1]
    assert [matrix.rank() for matrix in ranks.values()] == [3, 1, 0]
    # Check a horizontal invariant representative for every chosen absolute class.
    relative_reps = []
    for r, af in sorted({(r, af) for r, af, _ in generators}):
        sector = Sector(sectors, r, af, boundary_witnesses=False)
        for key in (k for k in generators if k[:2] == (r, af)):
            j = key[2]
            supplied = polynomial(sectors[r, af]["representatives"][j]["polynomial"])
            relative = action.relative_projection(supplied)
            assert not jets.q0(relative)
            coeffs, _ = sector.decompose(relative)
            assert coeffs == {j: exact(1)}
            relative_reps.append(
                coordinates({sector.index[m]: c for m, c in relative.items()})
            )
    return {
        "basis_order": "ascending (Rw, antifield number, zero-based cohomology index)",
        "exterior_column_order": "for each listed generator: 1, tr(c), tr(c^3), tr(c) tr(c^3) on the left",
        "free_basis_determinant_in_original_basis": str(determinant),
        "basis_size": len(basis),
        "homogeneous_generators": [list(k) for k in generators],
        "horizontal_invariant_representatives_in_original_cochains": relative_reps,
        "reduced_d2_columns_in_generator_order": reduced,
        "reduced_dimensions_at_R_1_2_3": dimensions,
        "reduced_outgoing_ranks_at_R_1_2_3": [
            matrix.rank() for matrix in ranks.values()
        ],
        "two_graded_commutators_verified_on_each_original_class": True,
        "exterior_relations_verified_on_each_original_class": True,
    }


def certify():
    data = json.loads(CERTIFICATE.read_text())
    assert data["complete"] and (data["Jw"], data["r"], data["W"], data["CS"]) == (
        20,
        "1/2",
        "0",
        "0",
    )
    sectors = {(s["Rw"], s["antifields"]): s for s in data["sectors"]}
    jets = Complex(20)
    operator = FullOperator(jets)

    def multiply(*factors):
        result = {(): Fraction(1)}
        for factor in factors:
            result = pmul(jets.algebra, result, factor)
        return result

    def q2(vector):
        image = operator.q2({m: exact(c) for m, c in vector.items()})
        return {m: Fraction(str(v)) for m, v in image.items()}

    def q0(vector):
        return jets.q0({m: exact(c) for m, c in vector.items()})

    tr_c, tr_dc, tr_ddc, tr_cubed, spin_two, spin_three = expressions(jets.algebra)
    assert all(not q0(p) for p in (tr_c, tr_cubed, spin_two, spin_three))
    two_loop = pscale(multiply(tr_dc, tr_ddc), Fraction(1, 2))
    assert not q2(spin_two) and q2(spin_three) == two_loop
    low = multiply(tr_c, spin_two, spin_three)
    low_target = multiply(tr_c, spin_two, two_loop)
    high = multiply(tr_cubed, low)
    high_target = pscale(multiply(tr_cubed, low_target), -1)

    result = {
        "certificate": str(CERTIFICATE.relative_to(PAPER.parents[1])),
        "certificate_sha256": sha256(CERTIFICATE.read_bytes()).hexdigest(),
        "theory": "GL(2)+1F, r=1/2, W=k=0, gauge-Cartan weight zero",
        "coefficient_convention": "rational Q2_hat, without N2",
        "spin_two": "-tr(B dc) + psi dphi",
        "spin_three": "-tr(B^2 dc)/2 + psi B dphi + psi (dB - dtr(B) 1) phi/2",
        "Q2_hat_spin_two": "0",
        "Q2_hat_spin_three": "(dtr(c))(d^2tr(c))/2",
        "coordinates": "zero-based indices in gl2_jw20.json",
        "arrows": [],
    }
    for weight, source, simple_target in (
        (12, low, low_target),
        (24, high, high_target),
    ):
        assert all(sum(jets.jw(x) for x in word) == 20 for word in source)
        assert all(sum(jets.rw(x) for x in word) == weight for word in source)
        assert all(sum(jets.af(x) for x in word) == 3 for word in source)
        assert not q0(source)
        image = q2(source)
        assert not q0(image) and not q0(simple_target)
        source_sector = Sector(sectors, weight, 3)
        target_sector = Sector(sectors, weight + 4, 1)
        source_class, _ = source_sector.decompose(source)
        target_class, _ = target_sector.decompose(image)
        # Independent action in the saved complete cohomology basis.
        mapped = {}
        for j, c in source_class.items():
            record = sectors[weight, 3]["representatives"][j]
            for i, value in record["cohomology_coordinates"]:
                padd(mapped, i, c * exact(value))
        assert mapped == target_class
        assert sectors[weight, 3]["d2_rank"] == 1
        assert target_class == ({1: exact("-1/2")} if weight == 12 else {0: exact(12)})

        difference = psum(image, pscale(simple_target, -1))
        residue, preimage = target_sector.decompose(difference)
        assert not residue
        source_basis = target_sector.source["basis"]
        witness = {tuple(map(tuple, source_basis[i])): c for i, c in preimage.items()}
        assert jets.q0(witness) == {m: exact(c) for m, c in difference.items()}

        result["arrows"].append(
            {
                "source_Rw": weight,
                "source_antifields": 3,
                "target_Rw": weight + 4,
                "target_antifields": 1,
                "source": (
                    "tr(c) spin_two spin_three"
                    if weight == 12
                    else "tr(c^3) tr(c) spin_two spin_three"
                ),
                "source_cohomology_coordinates": coordinates(source_class),
                "full_Wick_image_terms": len(image),
                "target_cohomology_coordinates": coordinates(target_class),
                "target_representative": (
                    "tr(c) spin_two Q2_hat(spin_three)"
                    if weight == 12
                    else "-tr(c^3) tr(c) spin_two Q2_hat(spin_three)"
                ),
                "Q0_preimage_of_Wick_image_minus_target": coordinates(preimage),
            }
        )
        if weight == 12:
            diagonal_b = {
                (field(0, 0),): Fraction(1),
                (field(1, 1),): Fraction(-1),
            }
            odd_jet = {(ghost(0, 0, 1), ghost(1, 1, 1)): Fraction(1)}
            factorization = pscale(
                multiply(diagonal_b, tr_c, odd_jet, tr_ddc), Fraction(-1, 2)
            )
            restricted = diagonal(image)
            assert restricted == factorization
            for entries in target_sector.source["Q0_columns"]:
                boundary = {target_sector.basis[i]: c for i, c in entries}
                assert not diagonal(boundary)
            # Extract one oriented ghost monomial and antisymmetrize the two B entries.
            ghosts = (ghost(0, 0), ghost(0, 0, 1), ghost(0, 0, 2), ghost(1, 1, 1))
            value = (
                restricted[(field(0, 0),) + ghosts]
                - restricted[(field(1, 1),) + ghosts]
            )
            assert value == 1
            result["diagonal_detector"] = {
                "restriction": "off-diagonal fields, matter and their jets vanish",
                "restricted_Wick_image": "-(B_11-B_22) tr(c) (dc_11)(dc_22) d^2tr(c)/2",
                "boundary_columns_killed": len(target_sector.source["Q0_columns"]),
                "detector": "B_11 coefficient minus B_22 coefficient on c_11 dc_11 d^2c_11 dc_22",
                "value": str(value),
            }
    action = ConstantGaugeAction(jets.algebra)
    relative_source = multiply(spin_two, spin_three)
    relative_image = q2(relative_source)
    relative_target = pscale(multiply(spin_two, two_loop), -1)
    for vector in (relative_source, relative_image, relative_target):
        assert action.horizontal(vector) == vector and not q0(vector)
        assert not action.apply(vector, 0, 1) and not action.apply(vector, 1, 0)
    relative_difference = psum(relative_image, pscale(relative_target, -1))
    relative_sector = Sector(sectors, 12, 1)
    residue, preimage = relative_sector.decompose(relative_difference)
    assert not residue
    source_basis = [tuple(map(tuple, word)) for word in relative_sector.source["basis"]]
    primitive = action.relative_projection(
        {source_basis[i]: c for i, c in preimage.items()}
    )
    assert q0(primitive) == {m: exact(c) for m, c in relative_difference.items()}
    assert diagonal(relative_image) == pscale(
        multiply(diagonal_b, odd_jet, tr_ddc), Fraction(1, 2)
    )
    indices = {m: i for i, m in enumerate(source_basis)}
    result["relative_product"] = {
        "source_Rw": 8,
        "source_antifields": 3,
        "target_Rw": 12,
        "target_antifields": 1,
        "source": "spin_two spin_three",
        "target_representative": "-spin_two Q2_hat(spin_three)",
        "restricted_Wick_image": "(B_11-B_22) (dc_11)(dc_22) d^2tr(c)/2",
        "full_Wick_image_terms": len(relative_image),
        "horizontal_invariant_Q0_preimage": coordinates(
            {indices[m]: c for m, c in primitive.items()}
        ),
    }
    result["exterior_module_at_spin_five"] = exterior_module(
        sectors, jets, action, tr_c, tr_cubed
    )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="replace the saved rational witnesses"
    )
    args = parser.parse_args()
    result = certify()
    if args.write:
        RESULT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        if json.loads(RESULT.read_text()) != result:
            raise ValueError(
                "The spin-five witness differs from the saved exact calculation."
            )
    print("Spin-five rank-one arrows verified at Rw=12,24. Diagonal detector = 1.")


if __name__ == "__main__":
    main()
