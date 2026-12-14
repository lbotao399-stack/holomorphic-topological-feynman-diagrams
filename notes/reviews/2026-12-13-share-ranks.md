# Grounded-potential check on all 410 four-share ranks

[Python replay](2026-12-13-share-ranks.py) ·
[Finite-field replay](2026-12-13-share-ranks.cpp) ·
[Full lower bounds](2026-12-13-share-ranks.json)

I obtain the same 410 lower bounds as the
[cycle computation](../../explore/circuit-general/bulk3-angular/share_rank.cpp)
with a second prime, different length and share samples, reversed
chain order and a seven-dimensional potential solve. Their sum is
**48,752**. The lower bounds use 17,244,775 determinants over the
field of 65,521 elements. Separately 1,230 rational tests compare
this Jacobian with the original ordered 16-edge volume. These tests
use no angular period or integration.

## Direct differentiation

Orient each chain from smaller to larger endpoint and suppress
its marked vertices. The new length $r_e$ is the sum of its
original lengths. Let $s_j$ be the fraction of that sum to the
left of mark $j$, indexing the marks at vertices 8 through 11 in
order starting at zero. For two marks these are ordered cumulative
fractions along the same chain. The source vectors
$\lambda_0,\lambda_1,\lambda_2$ are the three unit vectors,
$\lambda_3$ their negative sum.

Let $A$ be the twelve-row incidence matrix with a positive entry
at the start, a negative one at the end, and column 7 deleted.
Write $a_e$ for its row at edge $e$, set
$B=\operatorname{diag}(1/r_e)A$ and put
$$
 Z=B(A^{\mathsf T}B)^{-1},\qquad
 W=I-ZA^{\mathsf T}.
$$
Take $b_v$ to be the unit column at $v$ for $0\le v<7$,
and $b_7=0$. If mark $j$ lies on chain $e_j$ starting at $u_j$,
the compressed flow is
$$
 Y=Z\sum_{j=0}^{3}(b_{u_j}-s_j a_{e_j}^{\mathsf T})
                      \lambda_j^{\mathsf T}.
$$
Indeed the weighted mean of the segment currents along a chain
has the right voltage drop. Each injection contributes $1-s_j$
at the first endpoint and $s_j$ at the second. By conservation
the current on the **last** segment of a chord $c$ is
$Y_c+\sum_{j:e_j=c}s_j\lambda_j^{\mathsf T}$.
Keeping one last segment off the tree for each chord gives five
independent original current outputs with three directions each.

For a length variation differentiation of $A^{\mathsf T}Y$ gives
zero since the compressed injections are held fixed. The explicit
conductance derivative of $Y$ before varying potentials has row
$-Y_e$ at edge $e$ and zero elsewhere in log length $r_e$.
The correction from the potential solve adds $Za_e^{\mathsf T}Y_e$.
For a share variation the injections instead change by
$-a_{e_j}^{\mathsf T}\lambda_j^{\mathsf T}$ and the last segment
also has its explicit derivative. Thus the Jacobian columns in
the three chord outputs at $c$ are
$$
 W_{c,e_j}\lambda_j^{\mathsf T}\quad(0\le j<4),\qquad
 -W_{c,e}Y_e\quad(1\le e\le11).
$$
Chain 0 fixes the overall length scale. These are the 15 columns
used in the independent calculation.

## Rational tests and the finite field

The volume density here is relative to ordinary $ds_j$ and
eleven log ratios. To compare it with the
[original reverse-tree determinant](verify_20261213_bulk3_angular.py)
in original log ratios, multiply by
$\prod_e\prod_{f\in e}(t_f/r_e)$ where $f$ runs over the original
segments of the chain. Indeed the Jacobian to ordinary lengths
on a chain with $m$ interior marks is $r_e^m$, and replacing
the scale by its logarithm gives one more factor $r_e$.
Changing which log length grounds the scale contributes only a sign,
as does changing integral cycle bases. Three rational assignments
per graph pass with one consistent sign. The program separately
checks every cycle, tree flow and mark location in the
[production input](../../explore/circuit-general/bulk3-angular/share_rank.py).

The finite-field implementation grounds vertex 7 before solving the
seven voltage equations. The prime is checked by trial division
and every inverse by multiplication. Unsigned 32-bit multiplication
suffices since $65520^2<2^{32}$. The fixed sample dimensions use the
[initial collision bound](../../explore/circuit-general/bulk3-angular/share_space.py)
plus two. All conductances are nonzero and singular grounded matrices
are discarded. Every recorded rank is therefore a lower bound in
characteristic zero. A nonzero minor is a nonzero rational function
in the conductances and the shares, since it has a nonsingular
specialization modulo the prime. The inequalities ordering the
shares and requiring positive lengths give a real open set, on
which the numerator of this minor cannot vanish identically.

Agreement of two finite-field computations alone gives no upper
bound. The [two-edge calculation](2026-12-13-current-cuts.md) proves
equality for 0 through 68, and the
[source-square calculation](2026-12-13-current-squares.md) proves
equality at 289 and 334. Elsewhere equality requires a separate
upper bound.

## Initial collision bound

The production solver uses the five cycle rows and eight particular
responses to injections at a vertex against vertex 7. They solve the
same Kirchhoff equations. Multiplying each three-direction Jacobian
by the loop metric on cycle coordinates and scaling the length columns
by their lengths or inverses changes the determinant by a nonzero
factor independent of the shares. Only the eleven length columns
depend on the shares and each is affine, giving total degree at most
eleven. In a source basis containing a specified injection as one axis
its share affects only five rows. One is already used by that share
derivative, giving degree at most four.

On a coordinate face suppose $m$ marks can inject only into $s$
vertices. There are at least $m-s$ independent directions for
testing the original sources which annihilate their effective
injections and vanish on the other marks. Indeed the coefficients
at the chosen $m$ marks solve $s$ linear equations and automatically
sum to zero. These directions give $5(m-s)$ rows of vanishing
length derivatives. At most $m$ share columns contribute there,
so the order at the face is at least $5(m-s)-m$. One may take the
maximum over subsets, and deduct the orders of already factored
polynomials. In particular on fixing two parallel shares to the
same endpoint, each extracted power of their difference costs one
unit of vanishing order.

The remaining degree constraints use the elementary basis
$s^a(1-s)^{d-a}$ in each variable, $0\le a\le d$. At 0 the
vanishing order of this basis element is $a$, at 1 it is $d-a$.
On a coordinate face the first transverse coefficients of elements
of the same minimal order are distinct monomials in the fixed
directions times independent basis functions in the free variables.
There can be no further cancellation of those first coefficients.
This justifies dropping precisely the columns excluded by the face
orders. Finally the coefficient of $s^t$ is
$(-1)^{t-a}\binom{d-a}{t-a}$ for $t\ge a$ and zero otherwise.
The rational rank of the tensor products of these rows at degrees
above the total cap gives the number of additional constraints.
The bounds used to size the independent samples need no sharpness
assumption.

Run from this directory with a C++17 compiler and the existing
Python graph and exact arithmetic dependencies.

~~~sh
python3 -B 2026-12-13-share-ranks.py | cmp - 2026-12-13-share-ranks.json
~~~
