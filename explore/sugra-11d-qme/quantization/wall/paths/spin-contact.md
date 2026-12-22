# The order-one contact on the two-spinor complex

Use the [wall derivative](../inserted.md#consistency-through-five-vectors) on the zeroth and second spinor coefficients of an insertion, evaluated on external skew matrices and vectors. The zeroth coefficient in this calculation is reflection-even. Use the [Clifford convention](clifford.md) for the second. Let $P$ be the first coefficient and $Z$ the second. Denote by $d=d_X+d_g$ the skew differential, by $d_S$ its extension with the spinors as an abelian ideal, and by $\beta P$ the substitution of the bracket of two spinors for one gauge input of $P$. The zero-order derivative on this pair of coefficients is
$$
       (P,Z)\longmapsto(dP,d_S Z+\beta P).
$$
All components use the prescribed invariant form and the signs of the left derivative. On a pure output only the zero-spinor coefficient contributes to a zero-order derivative.

The operator $T(P,Z)$ is the [two tree terms and one hexagon](../inserted.md#three-operations) with only skew and vector arguments externally. Its spinor loop uses the reflection-even part of the chiral trace. Before any finite-rank relations among the external skew matrices, the formal-trace identity at dimension sixteen is
$$
               d T(P,Z)+T(dP,d_S Z+\beta P)=0 .                    \tag{1}
$$
In particular if $dP=0$ and $d_S Z+\beta P$ has only $m-l\ge7$, then the formal output is closed. Here $2m$ is the Clifford degree and $l$ the spinor differential order. This last statement holds through five vector arguments if the second equation holds only through five and the first through six.

## Why the identity is formal

The heat identity [for arbitrary inputs](../heat.md#the-two-identities) can be used with a metric antisymmetric product before Jacobi. To justify (1), vary the auxiliary orthogonal dimension $N$ over sufficiently large multiples of eight. Use $\mathfrak{so}_N$ with the same multiple of the vector trace as the restriction of $B$ at sixteen, and one chiral spin representation with symmetric pairing. With two skew arguments the product is the usual bracket. A skew argument acts on the spin representation by the Clifford lift. The spinor-spinor product is fixed by cyclicity for this metric. No Jacobi relation on three spinors in large dimension is assumed.

At order zero the possible defect of this input has four spinor arguments. Indeed the product is invariant for the metric, and the Jacobi tensor paired with the fourth argument is alternating. With at most two spinors Jacobi follows from the skew algebra and its representation. An odd number is impossible by the central sign. The gauge transport and bulk terms use just the same metric cancellations as in the [initial computation](../initial.md#order-zero).

Differentiate $\mathcal F'\mathcal F=0$ on the pair $(P,Z)$ and keep order one in the [determinant grading](../heat.md). Only two terms of the form $\mathcal F''((P,Z),\mathcal F)$ need to be checked.

1. With the order-zero defect, an order-one tree containing that wall input as a leaf retains its spinors. In an order-one loop the six-cycle argument remains valid for the two marked wall inputs, since it uses the time rows and the bulk potential count. There are at most two internal spinor slots at each marked vertex. Four cannot be consumed.
2. With the order-one defect the Hessian has order zero. There is only the ordinary open bracket between wall inputs, since the order-zero bulk vertex has just one potential and the bulk defect itself is zero. Only the zero-spinor coefficient of the order-one defect can contribute on pure external arguments.

For fixed arity the identities obtained this way are identities in the formal skew trace algebra, with coefficients polynomial in $N$ and $2^{N/2-1}$. Indeed all metric lines give ordinary index pairings. Closed index loops give $N$. A chiral spin loop in sufficiently large dimension gives its scalar Clifford coefficient times $2^{N/2-1}$, since no volume term of length $N$ can occur. With $N$ larger than twice the number of skew inputs the formal contractions are independent by orthogonal invariant theory, after the usual cyclicity and reversal projections. Slot permutations and quotients by total derivatives are independent of $N$. Each coefficient identity holds identically in the two parameters. A nonzero coefficient of the largest exponential power would dominate the smaller powers for large multiples of eight.

Specialize to $N=16$ and chiral trace dimension $128$. This gives precisely reflection averaging on the spin trace. The pure order-one defect vanishes by the [initial hexagon identity](../initial.md#order-one). That equality is formal since it has at most six skew arguments and no relation in this range. Thus the second Hessian term also vanishes. The remaining differentiated identity is (1). The same argument at order zero, or the semidirect representation identity, gives $d_S^2=0$ and $d_S\beta+\beta d=0$.

An actual reflection-odd pure term cannot contribute to the reflection-even output directly. Its two-spinor substitution has $m=7,l=0$ by the chirality identification after integrating by parts off the entire bracket. The trace test therefore ignores it in (1). No neglect of the spinor component of the open propagator is implicit here.

## Projection to nine degree-two factors

Let $\pi_9$ select products of exactly nine cyclic Lie-degree-two factors in the [formal cyclic decomposition](../projection.md#returning-to-the-bulk). This projection commutes with $d$ and never increases the number of cyclic factors. Each single trace is split by symmetrizing Lie words in it. The projection does not factor it into smaller traces.

For a two-spinor monomial let $a$ count the existing closed cycles, and put
$$
                           L=2a+m+l .
$$
In a hexagon with $k\le5$ gauge actions the scalar Clifford trace pairs the $2m$ exterior indices with indices of those actions. Each new closed cycle uses at least two of the $m$ open paths and $k$ new skew matrices counted together. A path cannot be closed against its own exterior indices, and a single skew matrix has zero trace. The maximal total number of nonempty cycles is therefore
$$
                     a+\left\lfloor(m+k)/2\right\rfloor .
$$
Thus $\pi_9 T(0,Z)$ vanishes on $L<13$. It also vanishes, before projection, on $f=m-l\ge7$ because $m>k$. The $L$ bound is used only on formal tensors. A finite-rank relation need not respect this number.

If the path is a fully symmetrized triple or quintuple of gauge matrices and there are six other cycles, it still cannot contribute. To reach nine cycles one needs all five gauge actions, one paired to the path and two other pairs. The trace with just one extra skew matrix is the completely symmetrized trace of four or six inputs by cyclicity. Its cyclic Lie degree is four or six. This excludes that term from $\pi_9$. In the first-jet exterior representative the derivative and odd-letter alternations have the same sign, giving exactly this symmetric colour product.
