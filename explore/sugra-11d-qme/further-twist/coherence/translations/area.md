# Translation area at planar weight twenty-two

Let $\mathfrak{ham}_2$ be the formal Hamiltonian vector fields on
the symplectic plane with coordinates $p,q$. A Hamiltonian of
polynomial degree $h$ has weight $h-2$. Constants are zero and
quadratics give the subalgebra $\mathfrak{sl}_2$. Let
$\mathfrak{ham}_2^0$ consist of fields vanishing at the origin.
Use continuous cohomology relative to $\mathfrak{sl}_2$ in this
section. Denote by $\omega$ the two-cochain evaluating the Poisson
bracket of two linear Hamiltonians, zero on other homogeneous
pairs. Then
$$
 \boxed{\quad
 H^7(\mathfrak{ham}_2^0,\mathfrak{sl}_2)_{24}
 \ \xrightarrow{\ \omega\wedge\ }
 H^9(\mathfrak{ham}_2,\mathfrak{sl}_2)_{22},
 \qquad 3\xrightarrow{\ \mathrm{rank}\ 1\ }1 .
 \quad}
$$
This is the same area operation as for the
[Gelfand–Kalinin–Fuks and Metoki classes](https://arxiv.org/abs/1407.4646).
In the [eleven-dimensional equation](stabilizer.md) the image
supplies a generator at $\hbar^4$.

## Relative chains

Follow the [exterior calculation](../planar.md#exterior-chains),
here sorting by degree and then by **increasing power of $p$**.
At each weight take exterior chains with the quadratic slots
removed and pass to coinvariants under $\mathfrak{sl}_2$.
For positions $s<t$ starting at zero put the bracket first, with
sign $(-1)^{s+t}$. Inserting the result at final position $l$
adds $(-1)^l$. For the present order the bracket reads
$$
 \{p^iq^{h-i},p^jq^{k-j}\}
  =(ik-jh)p^{i+j-1}q^{h+k-i-j-1}.
$$
Discard constants, quadratics and repetitions. A discarded
quadratic in the first bracket can act on the other letters in
the second bracket. This is why the square vanishes **in
coinvariants**. Before taking them, 34 of 73 tested squares
are nonzero, all equal to the omitted linear actions.

Write $C$ for the relative chains of weight 22, $E$ for the
subcomplex with at most one linear Hamiltonian and $Z$ for the
translation-free chains at weight 24. The bracket cannot increase
translation count. In $C/E$ the first two slots are $q,p$.
Deleting them with the coefficient $\omega(q,p)=-1$ gives the
short exact sequence in degree $n$
$$
 0\longrightarrow E_n\longrightarrow C_n
 \longrightarrow Z_{n-2}\longrightarrow0 .
$$
Indeed $\Lambda^2$ of the translation representation is trivial,
taking coinvariants is exact in each finite-dimensional piece and
removing two slots preserves every remaining positive bracket sign.

The following ranks are for the outgoing boundary. The first term
in each list has the degree in the second column. Undisplayed
chain groups of $C,Z$ vanish.

| Chains | First degree | Dimensions | Outgoing ranks |
|---|---:|---|---|
| $C$ | 2 | 1, 15, 199, 1148, 3601, 7231, 9842, 9019, 5375, 1995, 437, 49, 1 | 0, 1, 14, 185, 963, 2638, 4593, 5249, 3769, 1606, 389, 48, 1 |
| $Z$ | 3 | 23, 229, 1091, 2897, 4281, 3534, 1628, 408, 49, 1 | 0, 23, 206, 885, 2012, 2266, 1268, 360, 48, 1 |
| $E$ | 9 | 4738, 1841 | 3235, 1503 |

Subtracting successive lower bounds gives
$$
 \begin{aligned}
 \dim H_9(C)&\le9019-5249-3769=1,\\
 \dim H_7(Z)&\le4281-2012-2266=3,\\
 \dim H_9(E)&\le4738-3235-1503=0.
 \end{aligned}
$$
The other bounds for $C,Z$ are zero. The Euler characteristics
$-1,-3$ force equality. The long exact sequence therefore gives
$$
 0\longrightarrow H_9(C)\longrightarrow H_7(Z)
   \longrightarrow H_8(E)\longrightarrow0,
 \qquad 1\longrightarrow3\longrightarrow2 .
$$
Dualizing gives the displayed area map, with kernel of dimension two.
Every cohomology class in the target has a representative containing
both translations. This conclusion needs no choice of a particular
preimage.

## Other weights used in the calculation

For full relative chains, [the two runs](ranks239.log)
[at different primes](ranks251.log) give the following. A lower
cutoff means only the indicated range is asserted.

| Weight | Degrees tested | Nonzero relative cohomology there |
|---:|---:|---|
| 8 | all | degree 7, dimension 1 |
| 14 | all | degree 9, dimension 1 |
| 18, 20 | all | none |
| 22 | all | degree 9, dimension 1 |
| 24 | all | none |
| 26 | $\ge13$ | none |
| 28 | $\ge12$ | none |
| 30 | $\ge17$ | none |
| 32 | $\ge16$ | none |

For example, at weight 28 the final four remaining dimensions
are exhausted in descending degrees by
$$
 63=63,\quad 889=63+826,\quad
 6144=826+5318,\quad 24129=5318+18811 .
$$
Taking linear cohomology first, absolute planar degrees are
obtained from the relative ones by adjoining scalar linear degree
zero or three. This gives an upper bound in every degree. At
weights 8, 14 and 22 it is exact since just one relative
degree survives. In particular the **absolute** weight-22
groups are one-dimensional in degrees 9 and 12 only.

## Rank certificates

The [character and rank verifier](verify.py) expands an exterior
factor for each monomial. At total weight $r$, degree $n$, and
translation cap $c$, a non-linear Hamiltonian has degree at most
$r+c+2$. Subtract diagonal-weight-two multiplicity from
diagonal-weight-zero multiplicity to obtain the rational dimension.
This is independent of the invariant tests in [the C++ code](ranks.cpp).

Group equal degrees $h$ occurring $m$ times and form
$\Lambda^m\operatorname{Sym}^h\mathbb C^2$. Write $W_j$ for its
diagonal weight $j$, $E_+=p\partial_q$ and $E_-=q\partial_p$.
For each $j\ge0$ choose functionals $\ell$ on $W_j$ annihilating
$E_-W_{j+2}$. The coefficients of the associated map to
$\operatorname{Sym}^j$ in front of $p^{j-l}q^l$ are
$$
 x\longmapsto \ell(E_+^l x)/l!,\qquad x\in W_{j-2l},\quad 0\le l\le j .
$$
In characteristic zero the higher summands at weight $j$ lie in
the indicated lowering image. On degree $j$ itself the indicated
raising power sends the monomial to $l!p^j$. This proves
equivariance. The code also tests both Lie actions on every
monomial. Couple the outputs in degree order by the
[transvectants](../planar.md#a-representative-with-one-list-of-polynomial-degrees)
$T_s$. A pair of degrees $a,b$ gives $a+b-2s$ for
$0\le s\le\min(a,b)$. Retain paths ending in degree zero.

For a prime $\ell_0=239$ or $251$ all the lowering maps above
have full column rank at the nonnegative target weights.
Use the pivot rows to solve the same equations with the same
free coordinates over rational numbers with denominators prime
to $\ell_0$. This lifts the modular functionals. The factorials
are units because all spins in the code have highest weight
below 80. The transvectants have integer coefficients. Consequently
every measured nonzero minor lifts. The source columns are ordinary
exterior words selected by evaluating the invariant functionals.
The target rows test their boundaries by these same constructions.
Even a subset of the target rows proves the recorded lower bound.
The program stops at the first whole block giving the required
rank. No zero modular minor is used as an upper bound.

The largest elimination accumulator is bounded by
$251+65000\cdot250^2<2^{32}$. Before reduction a boundary entry
sums at most $\binom{18}2$ products of size at most $250^2$.
A transvectant has magnitude bounded in the modular computation
by $80\cdot250^5<2^{63}$. Degree, exterior offsets, matrix
dimensions and multiplicity bounds are asserted in the program.

## Independent calculations and replay

The [entry audit](audit.py) extracts data with a
[probe](probe.cpp) and independently recomputes exterior minors
of finite shear matrices, using rational highest coefficients.
For the transvectant it extracts monomial coefficients from
$$
 T_s((A p+B q)^a,(C p+D q)^b)
 =\frac{a!b!}{(a-s)!(b-s)!}(AD-BC)^s
 (A p+B q)^{a-s}(C p+D q)^{b-s}
$$
and divides by the two binomial multiplicities.
The [audit output](audit.log) checks 2512 degree profiles at
weight 22, 10831 exterior coefficients, 49336 transvectants,
66285 assembled scalar entries and 60836 signed brackets per
prime. Of 2235 words, 812 test deletion of the two translations.
The audit uses the large rank logs as inputs. The
[separate raising elimination](../verify/check_ambient_ends.py)
checks the [high endpoints](../verify/check_ambient_ends.log).
The small weights 8 and 14 agree with the earlier
[raising](../verify/check_positive.log) and
[relative](../verify/check_relative.log) calculations.

Run with assertions. The two full eliminations are the long steps.

```sh
set -eu
d=$(mktemp -d)
c++ -std=c++20 -O3 -ftrapv ranks.cpp -o "$d/ranks"
c++ -std=c++20 -O2 -ftrapv probe.cpp -o "$d/probe"
for p in 239 251
do
    python3 -B verify.py "$d/ranks" "$p" | cmp - "ranks$p.log"
    "$d/probe" "$p" > "$d/p$p.dat"
done
python3 -B audit.py ranks239.log "$d" | cmp - audit.log
python3 -B ../verify/check_ambient_ends.py | cmp - ../verify/check_ambient_ends.log
```
