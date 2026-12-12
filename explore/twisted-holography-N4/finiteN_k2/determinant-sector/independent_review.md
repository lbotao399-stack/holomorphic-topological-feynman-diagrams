# Independent internal review of the rectangular summands

9 December 2026. This is an independent calculation and code review within
the project, not external peer review. The reviewed claim concerns every
rectangular summand of the original one-flavour, tree-level relative
complex. It does not classify arbitrary partitions or prove the full
finite-flavour onset conjecture.

## Completeness of the polynomial chain space

The determinant-character reduction is valid: on the invertible-matrix
open set, independent changes of the row and column coordinates reduce
the matrix to the identity. A semi-invariant is determined by its value
there. Its stabilizer is the diagonal general linear group. Polarizing the
commuting endpoint variables reduces its invariant tensors to contractions
of vectors with covectors. The exterior endpoint variables then give the
four contractions and exterior relations written in `README.md`.

At fixed numbers of the two types of endpoints, the even invariant space
has the following dimensions:

* At exterior degree zero, only \(z^b\) occurs.
* For \(1\le a\le q-1\), its basis is
  \(z^bu^a\) and \(z^{b-1}vwu^{a-1}\).
* At \(a=q\), the exterior relation identifies the second monomial with
  \(-z^bu^q/q\); only one vector remains.

The two middle vectors are independent. Choosing the commuting endpoints
outside the common exterior support makes the first vector nonzero and
the second zero. Choosing distinct missing vector and covector directions
makes the second vector nonzero while the first vanishes. These choices
are available exactly for \(1\le a\le q-1\). The odd vectors
\(z^bvu^a\) and \(z^bwu^a\) have different exterior endpoint degrees;
each exists exactly for \(0\le a\le q-1\).

The generic determinant-divisor calculation gives **exact pole orders**,
not only upper bounds. At \(X=\operatorname{diag}(t,1,\ldots,1)\):

1. \(z^b\) has pole order \(b\).
2. \(z^bu^a\), for \(a\ge1\), has pole order \(b+1\).
3. The leading pole of the other even vector is the negative of the
   leading pole of the first divided by \(a\). Therefore the unique
   cancellation is
   \[
   z^bu^a+a z^{b-1}vwu^{a-1}.
   \]
   Its pole order is exactly \(b\): set both first-direction exterior
   endpoints to zero. The first term then has a nonzero order-\(b\)
   coefficient supported in the remaining \(q-1\) directions, whereas
   the second term has pole order at most \(b-1\). This works precisely
   when \(a\le q-1\).
4. Each odd vector has pole order exactly \(b+1\). For the vector
   containing \(v\), set the first-direction \(\beta\) to zero but keep
   the first-direction \(\alpha\). The coefficient containing that
   \(\alpha\), the two commuting first-direction endpoints and
   \(u^a\) in the remaining directions is nonzero. Interchanging the
   exterior endpoints proves the assertion for \(w\).

Thus multiplication by \((\det X)^n\) gives precisely the basis in
`rectangles.md`: the even combination allows \(b\le n\), whereas the
other even and both odd vectors require \(b\le n-1\). At \(a=q\),
the cancellation combination is identically zero. No additional vector
at a larger antifield degree can cancel its pole. Since the determinant
is irreducible and is the only denominator, these generic-divisor tests
also suffice for global polynomial extension.

The basis count is
\[
(q+1)+2qn+qn+q(n-1)=1+4qn.
\]
The charge condition then attaches \(m^{N-a+b}\). Removing negative
powers is correct and does not require localization at \(m\).

## Relative quotient and all cohomology groups

Applying the original relative operator to an odd vector gives exactly
\[
R(z^{b-1}vu^a)=z^bu^a+a z^{b-1}vwu^{a-1}.
\]
Its source at weight \(N+1\) has the same nonnegative power of \(m\)
as the target at weight \(N\). No endpoint case is lost. Applying it
to \(z^bu^{a+1}\) gives
\[
R(z^bu^{a+1})=(a+1)z^b(v-w)u^a.
\]
The required source is polynomial for every odd vector retained in the
target. These are all relative relations. In particular, the entire
bottom degree \(-2n\) vanishes in the quotient.

The original differential gives the two bidiagonal matrices printed in
the proof. For \(b\ge1\), the coefficient of the next basis vector is
\[
\frac{(N+b-a)(a+b+1)}{a+1}.
\]
For \(q\le N+b\), all entries of its square shifted diagonal are
nonzero. For \(q\ge N+b+1\), the same entries give a nonzero
\((N+b)\)-row minor of a matrix with \(N+b+1\) columns. The
even-to-odd maps vanish in the quotient. The separate \(b=0\) matrix
has full column rank and a one-dimensional cokernel exactly for
\(q\le N\). Hence the complete cohomology is exactly the one stated
in the general theorem.

The displayed cycle coefficients satisfy the row recurrence because
their successive ratio is
\[
-\frac{(N+b-a+1)(a+b)}{a(q-a)}.
\]
At \(q=N+b+1\), direct substitution into the unquotiented
differential gives the relative primitive with coefficient
\(N+2b+1\). Both its ordinary invariant coefficient and its
\(vw\) coefficient obey this identity separately. Thus this is an
original relative cycle, not a cycle obtained by deleting an uncomputed
boundary.

The complementary-minor formula in `full_cycle.py` makes both sides
global polynomials. Because the differential has no matrix derivative,
multiplying by further determinant powers preserves the identity.
The first quotient coefficient is one and there is no even-to-odd
boundary, proving non-exactness. The antifields in every term give zero
under the original Berezin map.

## Independent replay

`independent_review_checks.json` records a separate replay using only
`polarized.py`: it enumerates original polynomial monomials, solves all
highest-weight raising equations, and computes the original differential
and relative images. It does not import the proposed invariant basis.
The cases are \((q,n,N)=(1,6,0),(2,3,1),(3,2,0)\). They give zero,
zero, and a single ghost-\(-3\) class, respectively. This includes a
height-three case and a width-six endpoint case outside the original
eleven-case list.

The broader archived checks have different roles: the original word
comparison checks signs and polarization; the independent highest-weight
enumerations check the finite chain spaces; the explicit expanded cycles
check global polynomial identities; and the original meson engine checks
one-matrix multiplicities. Two-prime rank agreement alone is not a
rational-rank proof. The constructed rational class together with a
one-dimensional modular upper bound does prove dimension one in the
new highest ghost degree. Other modular dimensions must retain their
finite-field qualification.

## Scope and scoring recommendation

The rectangular theorem is accepted within the stated one-flavour,
tree-level scope. It is a new infinite family with complete chain spaces,
all differentials, exact cycles, and non-exactness. It merits a bounded
**B6 increase of one half**, from 5.625 to 6.125. Assign this result to
B6 only: do not also award B1 credit for the same finite-rank classes.
The remaining 1.875 points still cover the unfinished normalized bulk
comparison, cochain dictionary, split/join normalization, other partitions,
and other flavour numbers. This recommendation does not use the requested
target score.

There is no new assertion here about the full rectangular ideal generated
under multiplication by matrix entries. Identifying every summand of that
module, proving all relations, and excluding other kernel classes require
a further argument.

## Subsequent complete one-flavour calculation

The further argument is now supplied in `all_partitions.md` and separately
reviewed in `review_quantum_line.md`. The original relative endpoint
calculation, its nonzero hook maps and its bounded matrix-degree filtration
identify the Akin–Weyman linear complex. Its stated published homology,
together with the original delayed augmentation, gives every partition of
the auxiliary one-flavour complex. The independent checks add 216 endpoint
hook pairs, 129 full highest-weight complexes and eight original one-matrix
finite-field tables. The complete rational theorem, rather than agreement
between the primes alone, supplies the rational multiplicities.

The bounded letter filtration also proves the physical classical
comparison in any charge sector whose maximum letter count is below
\(2N+4\). Beyond that range the partition formula remains auxiliary
unless the physical letter differential vanishes, as it does in the
one-matrix sector. General auxiliary flavour number, the quantum brane
differential and the normalized bulk comparison remain open.

The final scoring recommendation is therefore a **total B6 increase of
three quarters**, from 5.625 to 6.375. This supersedes the earlier
rectangle-only recommendation of one half; the two increments are not
added. There is no duplicate B1 credit. The recommendation reflects the
complete one-flavour module and exact onset, with the remaining physical
and general-flavour gates retained.
