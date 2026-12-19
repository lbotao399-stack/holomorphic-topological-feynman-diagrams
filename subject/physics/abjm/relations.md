# Trace relations with magnetic charge at level two

[Belin, Singh, Vadalà and Zaffaroni](https://arxiv.org/abs/2512.04146)
(BSVZ), (5.10)–(5.11), count 434 scalar classes at order $x^3$
for $U(2)_2\times U(2)_{-2}$. Here are all 136 relations among
the indicated 570 products, including the mixed coefficients.
The trace representatives are fixed by their values on separated
branes. The last section identifies the physical input to this
choice.

## 1. A basis and the complete relations

Use the four scalar labels $Y_I=(A_1,A_2,B_1,B_2)$ of BSVZ (2.11).
The superscript in parentheses labels a brane. For an even-degree
monomial $f$, write
$$
 p(f)=f(Y^{(1)})+f(Y^{(2)}).
$$
The charge of $f$ is half the number of $B$ letters minus half
the number of $A$ letters, in the sign convention of their Table 5.
The two independent sign changes and interchange of the branes
act on the coordinates. Write $f,g,h$ for quadratic monomials.
A direct expansion gives
$$
\boxed{\displaystyle
 2p(fgh)=p(fg)p(h)+p(fh)p(g)+p(gh)p(f)-p(f)p(g)p(h).}
$$

A term on a single colour occurs $3-1=2$ times on the right.
With two occupied colours there is exactly one coincident pair
of the three labelled factors, so the coefficient is $1-1=0$.
This keeps the correct multiplicity also when factors coincide.

For every sorted sextic, choose its pairing into consecutive
letters. For each **other unordered triple** of quadratic monomials
forming that sextic, subtract the two right sides. These differences
are the requested relations. For example, the two splittings
$(A_1^2,B_1^2,A_2B_2)$ and $(A_1B_1,A_1B_1,A_2B_2)$ give
$$
\begin{aligned}
 &\big(p(A_1^2)p(B_1^2)-p(A_1B_1)^2\big)p(A_2B_2)\\
 &\quad=p(A_1^2 A_2 B_2)p(B_1^2)
         +p(B_1^2 A_2 B_2)p(A_1^2)
         -2p(A_1B_1 A_2 B_2)p(A_1B_1).
\end{aligned}
$$
The first product involves traces of charges $-1,+1,0$.

There are $\binom{12}{3}=220$ unordered triples and
$\binom{9}{3}=84$ sextics. Each difference has its own
nonpreferred triple with coefficient $-1$. Hence there are
$220-84=136$ independent relations. All $10\cdot35=350$
products $p(f)p(g h)$ with the quartic taken once are independent
modulo single-colour terms. Indeed their components of bidegree
$(2,4)$ in the two branes are distinct monomials. The other
possible orbit type is $(6,0)$, giving 84 more independent
classes $p(fgh)$. The boxed identity lets one replace each
such single trace by the preferred triple. Thus the 434 products
form a basis, proving completeness.

To see the splitting of the relations, the symmetric matrix of
quadratic traces has entries $p(Y_IY_J)$. It is a sum of two
rank-one matrices. Its three-rowed minors vanish. After removing
the ten symmetric cofactors there are no further pure triple
relations. Equivalently [exact column elimination](relations.py)
gives ranks $210$ and $350$ on the two sets of products, hence
$210+350-434=126$ mixed relations. The [replay](relations.log)
also checks the identities coefficient by coefficient, with
charges retained.

| topological charge | $-3$ | $-2$ | $-1$ | $0$ | $1$ | $2$ | $3$ |
|---|---|---|---|---|---|---|---|
| scalar classes | 22 | 56 | 89 | 100 | 89 | 56 | 22 |

Run `python subject/physics/abjm/relations.py`.

## 2. Arbitrary rank and degree

For $N$ branes now let $p(f)$ be the sum over their $N$ labels.
For positive even-degree monomials $f_1,\ldots,f_r$ the sum of
their assignments to **distinct** branes is

$$
 \sum_{\substack{\pi\\\mathrm{partitions\ of}\ \{1,\ldots,r\}}}
 \prod_{C\in\pi}
 (-1)^{|C|-1}(|C|-1)!\,
 p\left(\prod_{j\in C} f_j\right).
$$

Indeed for any particular assignment, a block can only lie
inside a fibre of equal labels. Within a fibre the sum is the
signed sum of permutations decomposed into cycles, since a
cycle on $d$ letters has $(d-1)!$ orders and sign $(-1)^{d-1}$.
The sign sum vanishes for every fibre of size greater than one
by pairing with a transposition.

Set this expression to zero for $r=N+1$. Together with linearity
these relations present the whole invariant ring in the variables
$p(f)$. The singleton partition has coefficient one. It reduces
a product of more than $N$ traces to products of strictly fewer
traces. For at most $N$ factors, the terms occupying the maximal
number of branes are independent for distinct multisets of
monomials. They also span every invariant by subtracting
lower-occupancy terms successively. In particular $p(f)$ with
degree above $2N$ can be eliminated by splitting $f$ into
$N+1$ nonconstant even monomials, since the coefficient for one
block is $(-1)^N N!$. The same argument with invariant monomials
works for any cyclic quotient on one brane.

## 3. When these are identities of chiral operators

The polynomial calculations above are unconditional. At level
two the following inputs suffice to lift them to the scalar ring.

1. Evaluation in supersymmetric vacua is a graded algebra map
   to functions on the diagonal branch
   $\operatorname{Sym}^N(\mathbb C^4/\mathbb Z_2)$ of
   [ABJM §2.3](https://arxiv.org/abs/0806.1218). It is enough to
   work first on its dense separated locus with regular polynomial
   restrictions. The ordinary alternating traces have their
   diagonal values.
2. The enhanced flavour $SU(4)$ commuting with the supercharge
   acts equivariantly on those values as in BSVZ §5. Its defining
   four scalar letters transform together.
3. The magnetic counting prescription of [CMZ](https://arxiv.org/abs/1607.05728)
   applies to this scalar ring. Its graded dimension is then
   [the symmetric product](flux.md), using the
   [all-rank conifold theorem](baryons.md).

For surjectivity, at degree $2d$ the image contains the value of
$\operatorname{Tr}((A_1 B_1)^d)$, namely $p(A_1^d B_1^d)$. Its
flavour orbit spans the $p(f)$ for **all** degree-$2d$ forms.
Indeed the powers of the raising and lowering operators on
monomials move one unit of degree between any two labels,
and have nonzero coefficients whenever the moved letter occurs.
The previous section proves generation. Equality of dimensions
now gives injectivity in every degree. This excludes a hidden
nilpotent kernel under these inputs. It fixes each trace used
in §1 as the unique lift of its indicated power sum, including
the charged ones. The Hilbert series alone would not fix those
lifts. No choice of a microscopic normalization for a bare
disorder field is needed.
