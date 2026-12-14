# Exact four-share rank and a scale integral at every unmarked two-edge cut

In the [five-loop bulk3 list](../../explore/circuit-general/fiveloop/enum_d3.json)
the graphs admitting a two-edge cut away from the four sources are
exactly 0 through 68. The 86 cuts give 64 partitions with side loop
numbers $1,3$ and 22 with $2,2$. The full four-share polynomial ranks
sum to **935** over these 69 graphs. The proof also integrates all
four relative scales with arbitrary polynomial current insertions
at fixed internal shapes.

[Program](2026-12-13-current-cuts.py) ·
[Exact ranks and orientation signs](2026-12-13-current-cuts.json)

## Splitting the current volume

Orient the cut edges $P,Q$ from side $A$ to side $B$. Call their
endpoints on each side $u,v$, respectively. Direct enumeration checks
that each connected side has distinct endpoints, two original marks
and $3h+1$ edges for its loop number $h$. Write $h_A,h_B$ for the two
loop numbers and $n=h_A+h_B+1$ for the total. Each side is therefore
another three-direction current problem with four marked vertices.

Let $\lambda_1,\lambda_2$ be the vectors at the marks on $A$ and
$\mu_1,\mu_2$ those on $B$, in increasing vertex order on each side.
Any three of the four vectors in the
[unit source frame](../../explore/circuit-general/bulk3-angular/README.md#current-and-orientation-conventions)
have determinant $1$ or $-1$. Write
$\Lambda=\lambda_1+\lambda_2=-\mu_1-\mu_2$.
At prescribed boundary potentials $1,0$ on $u,v$, let $f_i$ be the
harmonic potentials at the marks on $A$ and $g_i$ those on $B$. Set
$$
 U=f_1\lambda_1+f_2\lambda_2,\qquad
 V=-g_1\mu_1-g_2\mu_2,\qquad
 \delta_A=f_1-f_2,\qquad \delta_B=g_1-g_2 .
$$
Write $R_A,R_B$ for the effective resistances between the two
endpoints in the respective isolated networks. For cut currents
$J$ on $P$ and $\Lambda-J$ on $Q$, the extra boundary injections on
$A$ are $-J,J-\Lambda$ and those on $B$ are $J,\Lambda-J$.
Reciprocity gives the potential drop from $u$ to $v$ as
$R_A(U-J)$ and $R_B(J-V)$ respectively. Indeed the response to a
unit dipole at $u,v$ is the indicated harmonic potential multiplied
by the resistance, and the inverse grounded Laplacian is symmetric.

For cut lengths $t_P,t_Q$ set
$$
 D=R_A+R_B+t_P+t_Q,\qquad
 (x_A,x_B,x_P,x_Q)=D^{-1}(R_A,R_B,t_P,t_Q).
$$
Subtracting the two drops gives $t_PJ-t_Q(\Lambda-J)$, hence
$$
 J=x_A U+x_B V+x_Q\Lambda .
$$
Use independent internal length ratios for the two side shapes.
Changing the scale of a side to its effective resistance has unit
Jacobian in logarithmic variables since the resistance is homogeneous
of degree one. The three remaining scale ratios span the open
simplex $x_A+x_B+x_P+x_Q=1$. With $x_P$ eliminated the determinant of
the scale derivatives of $J$ is $\det(U,V,\Lambda)=\pm\delta_A\delta_B$.

Take as outputs $J$ followed by the two sets of side chord currents.
This is an integral cycle basis, obtained by joining the two side
trees by $Q$. Internal currents depend on the scales only through
$J$. Subtract their $J$ derivatives times the first three rows,
leaving the shape derivatives with $J$ fixed. For the side reference
problems put unit vectors on the two marks and $u$, with negative
sum at $v$. Each group of three output currents for one chord is
then transformed by the corresponding source matrix. Its determinant is
$$
 \det(\lambda_1,\lambda_2,-J)=\pm x_B\delta_B,\qquad
 \det(\mu_1,\mu_2,J)=\pm x_A\delta_A .
$$
Thus if $D_A,D_B$ are the signed reference densities in internal log
ratios, the signed total density in those ratios and ordinary
$dx_A\,dx_B\,dx_Q$ is
$$
 \pm D_A D_B\,\delta_A^{h_B+1}\delta_B^{h_A+1}
                 x_A^{h_B}x_B^{h_A}.                                      \tag{1}
$$
The sign is constant for fixed orders and orientations. The powers
of the potential differences are signed. The row operations used no
division by either difference, so the identity includes zero loci.

For example the integral of the scale factor alone is
$h_A!h_B!/(n+2)!$. Multiplication by
$x_A^{r_A}x_B^{r_B}x_P^{r_P}x_Q^{r_Q}$ for nonnegative integers
$r_A,r_B,r_P,r_Q$ changes this integral by the factor
$$
 \frac{(h_B+1)_{r_A}(h_A+1)_{r_B}r_P!r_Q!}
 {(n+3)_{r_A+r_B+r_P+r_Q}},
 \qquad (a)_j=\prod_{i=0}^{j-1}(a+i).
$$
Every internal current is affine in $J$ at fixed shape. This supplies
the scale integral of any polynomial in the original currents by
expanding in the four fractions. The two shape integrations remain.

## Exact factorization of the ordinary numerator

For each network let $\Psi$ be the sum of products of lengths off
a spanning tree. Define $P_G$ by the signed log density
$P_G\prod_e t_e/\Psi_G^{n+3}$, and similarly $P_A,P_B$ on the sides.
These are the [current numerators](../../explore/nonSP/verify/k4_periods/README.md#a-linear-determinant-for-the-current-numerator).
In the joined tree cycle basis the metric contains both internal
cycle blocks and one crossing row. Eliminating the internal blocks
minimizes the energy with one unit through the crossing cycle.
The minimum is $D$, so $\Psi_G=\Psi_A\Psi_BD$. Put
$$
 L_A=\Psi_A R_A\delta_A,\qquad L_B=\Psi_B R_B\delta_B .
$$
The Jacobian from three logarithmic scale ratios to ordinary simplex
coordinates is $x_Ax_Bx_Px_Q$, by differentiating $x_i/x_P$ in
logarithms for $i=A,B,Q$. Multiplying (1) by this factor and
substituting for $\Psi_G$ yields
$$
 P_G=\pm(P_A L_A^{h_B+1})(P_B L_B^{h_A+1}).                               \tag{2}
$$
In particular the two cut lengths have disappeared. The total degree
is $h_A^2+h_B^2-2+2(h_A+1)(h_B+1)=n^2-1$.

For the polynomial $L_A$, take any fixed path between the two
marks in order. For each spanning tree, the path from $u$ to $v$
carries the tree dipole. Sum the lengths of its edges shared with
the fixed path, with a negative sign for opposite orientations,
then multiply by the product off that tree. Summing over trees
gives $L_A$. To see this, the normalized tree average conserves
current. Its voltage around each cycle is zero because the terms
with a traversed tree edge removed have common weight, the product
off the remaining two-forest. The cycle crosses that forest cut
equally in both directions. The average is thus the electrical
dipole, and its drop between the marks is $R_A\delta_A$.
The second side uses the same calculation.

## Rank and replay

On each chain use its total length and the two or one ordered
cumulative resistance fractions at its marks. The ordinary length
Jacobian is a power of the total length, independent of the fractions.
So are the cycle metrics and the resistances $R_A,R_B$.
For each mark the share degree of $P_A$ is at most $h_A-1$
by the path degree bound in the current determinant. Its harmonic
potential varies linearly along the chain, so the share degree of
$L_A$ is at most one. The product on side $A$ therefore has degree
at most $h_A+h_B=4$ in each of its two shares, as does the other side.

Group each side polynomial by length monomials and take the rank
over the rationals of the integer coefficient rows on its $5^2$
share monomials. Scaling a nonzero row by its signed content and
removing repeated rows preserve this rank. The span agrees with
that from positive length evaluations since a polynomial vanishing
on all such assignments is zero. By (2) the full coefficient
matrix is a tensor product up to permutations and orientation.
Its rank is the product of the two side ranks. This gives both
bounds without a sampling assumption.

| Rank | 1 | 4 | 6 | 8 | 9 | 10 | 12 | 16 | 22 | 32 | 40 | 64 | 80 | 100 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Graphs | 15 | 3 | 12 | 3 | 6 | 3 | 6 | 9 | 6 | 1 | 1 | 2 | 1 | 1 |

The replay enumerates pairs of unmarked edges in input order.
For each retained cut, the first nonzero rational evaluation fixes
the orientation sign in (2) using the
[original reverse-tree determinant](verify_20261213_bulk3_angular.py).
All three evaluations per cut are nonzero and agree with this sign,
giving 258 exact comparisons. Distinct cuts of the same graph must
give identical ranks. The receipt stores the rank by graph index,
the sign by cut order, and a digest covering the cut and both side
coefficient counts and ranks. Run from this directory.

~~~sh
python3 -B 2026-12-13-current-cuts.py | cmp - 2026-12-13-current-cuts.json
~~~
