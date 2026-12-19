# Completeness at high spin for odd length

Consider the derivative-free relative complex at length $Y=7+2n$.
Write $d=3Y-\deg_\theta$. Equivalently $2J_L=2Y-d$. At a fixed
odd-coordinate weight the incoming, middle and outgoing spaces have
lengths $Y-1,Y,Y+1$. The calculation in this note bounds the
classical middle cohomology for $0\le d\le9$.

Let $a$ count the one-index scalars, $b$ the two-index fermions and
$k$ the field strengths $x_{123}$. At length $Y+t$,

$$
 2a+b=d+3t,\qquad k=7+2n+t-a-b,\qquad 0\le b\le9.
$$

Thus at $t=-1,0$ there are only finitely many scalar and fermion
multidegrees independent of $n$. The field-strength exponents are
unbounded. The map below removes them without dropping a colour
component.

## Restriction to a regular orbit

For each homogeneous multidegree put $x_{123}=h$ in the basis of
[the coefficient calculation](ward.md). Restriction is injective on
invariants since scalar multiples of the orbit of $h$ are dense
in $\mathfrak{sl}_2$ and $k$ is fixed. The same holds after varying
$a,b$ at fixed length since every remaining monomial recovers $k$.

For fixed $a,b$ decompose the remaining polynomials into integer
colour spins. The symmetric power of $k$ copies of the adjoint is
the sum of spins $k,k-2,\ldots$ down to zero or one, each once.
Indeed in weight $j\ge0$ the monomials have exponents
$(s+j,k-2s-j,s)$ on the three colours. Subtracting the count at
$j+1$ gives precisely that list. Pairing equal irreducibles to the
singlet and restricting gives their weight-zero lines. They do not
vanish by injectivity.

It follows that the image consists of weight-zero polynomials of
Weyl parity $(-1)^k$ killed by $D_E^{k+1}$, where $D_E$ is the
infinitesimal $e$ action on the other fields. Indeed the Weyl
element interchanges $e,\mathrm f$ and negates $h$. On the
weight-zero line of spin $j$ it acts by $(-1)^j$ as seen on the
middle monomial of the binary form of degree $2j$. Exactly the
first $j$ applications of a root generator to that line are
nonzero. This proves sufficiency as well as necessity.

With $D_F$ the analogous action of $\mathrm f$, the two orbit
derivatives and the radial derivative of an invariant $X$ at
$x_{123}=h$ are

$$
 \partial_e X=\tfrac12 D_E X,\qquad
 \partial_{\mathrm f} X=-\tfrac12 D_F X,\qquad
 \partial_h X=kX .
$$

These follow from $[e,h]=-2e$, $[\mathrm f,h]=2\mathrm f$ and
homogeneity. Apply $\widetilde Q_0$ to the remaining polynomial
and add the three derivatives with the corresponding components
of $\widetilde Q_0x_{123}$ on the left. This gives the exact map
on the restriction. In particular its entries are affine in $n$
whenever the input basis stays fixed.

## Finite list of matrices

For each flavour $i$, $Y-\theta_i$ is nonnegative, with total $d$.
Sort this triple as $r_1\ge r_2\ge r_3$ and take the two differences
$r_1-r_2,r_2-r_3$. The two raising actions in
[the component code](../n4su2.py) replace $1$ by $2$ and $2$ by
$3$ in the subsets, with exterior signs. Their common kernel at
the indicated weight counts multiplicities. This is a choice of
positive roots. In particular gaps $(0,1)$ label the three
components obtained by adding one odd index to equal charges.
The differential commutes with these actions. Reductivity permits
taking the same highest-weight spaces before or after cohomology.

[The calculation](band.py) enumerates all 53 triples for $d=0,\ldots,9$.
It takes colour weight zero and the Weyl parity by signed permutation,
then the two flavour kernels and finally the colour power kernel.
For both the incoming and middle spaces the last condition removes
nothing at $n=2$, for every triple. Increasing $n$ increases $k$ by
two, preserving parity and weakening that condition. All $k$ in
the enumeration are nonnegative at $n=2$. Hence the same bases
work for all $n\ge2$.

Take independent columns at $n=2$ in their given order. Take the
pivot coefficient rows of the transpose restricted to those columns.
In both maps the square minor at variable $n$ is the determinant of

$$
 M(2)+(n-2)\big(M(3)-M(2)\big),
$$

where $M$ denotes the selected submatrix. The outgoing target consists
of ordinary monomial coefficients on the restriction, so no basis
of a varying target is used. All 106 determinants, including empty
minors, are given in [band.log](band.log). None has an integer root
at $n\ge2$. For example, at $d=9$ the singlet minors of sizes six
and twenty are $-512(n+1)(n+2)$ and $2^{44}$.

Here are all cases with a positive upper bound. The three entries
in each column are the middle dimension, incoming rank and outgoing
rank at the indicated integer. In the last column the two ranks
serve as lower bounds for all larger integers.

| $d$ | gaps | $n=0$ | $n=1$ | $n=2$ |
|---:|---|---|---|---|
| 6 | $(0,0)$ | $12,4,7$ | $14,4,9$ | $14,4,9$ |
| 7 | $(1,0)$ | $21,5,15$ | $27,5,21$ | $27,5,21$ |
| 8 | $(0,1)$ | $25,11,13$ | $40,13,25$ | $42,13,27$ |
| 9 | $(0,0)$ | $11,4,6$ | $25,6,17$ | $28,6,20$ |
| 9 | $(1,1)$ | $29,13,16$ | $59,18,40$ | $66,18,47$ |

At $n=0$ the bound is $1+3+3+1=8$. At every $n\ge1$ it is
$1+3+6+2+8=20$. The [explicit independent states](README.md)
attain both bounds. The last six checks in the log reconstruct
the singlet domain and middle at $d=9$ without fixing $x_{123}$
and compare every restricted differential.
