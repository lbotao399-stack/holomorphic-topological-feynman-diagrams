# The level-24 threshold state in the giant-graviton complex

At tree level and physical gauge rank two, the Budzik–Gaiotto Berezin map is surjective in the entire derivative-free sector $(4,4,4;0,0)$ for every auxiliary flavour number $k\ge1$. Its image has dimension **1,757** over $\mathbb Q$. Products of gravitons give 1,756 dimensions. The remaining class is the seven-letter threshold operator $\mathcal O_0$. A single auxiliary flavour already lifts it. The construction also gives a lift at $k=2$, where the unreduced charge space has dimension 1,055,399,098,872 at ghost number $-5$. [Meson complex and integration, §4.5](https://arxiv.org/html/2611.18539v1) · [Threshold operator, (2.1)–(2.6)](https://arxiv.org/html/2209.12696v5) · [Earlier dimension count](../REPORT.txt)

## The three-fermion calculation

Use the derivative-free coefficients of the repository superfield with classical differential $QC=C^2$. The coefficients of $\theta^1,\theta^2,\theta^3$ are the even matrices $X,Y,Z$. The coefficients with ordered subsets $23,31,12$ are the odd matrices $\beta_1,\beta_2,\beta_3$. In particular the stored coefficient at $13$ enters $\beta_2$ with a minus sign. Then

$$
Q\beta_1=[Y,Z],\qquad Q\beta_2=[Z,X],\qquad Q\beta_3=[X,Y].
$$

In the notation $(mX)$ of the threshold calculation, use fundamental matrix traces and remove the central colour,

$$
(mX)=\operatorname{tr}(\beta_m X)
 -\tfrac12\operatorname{tr}(\beta_m)\operatorname{tr}(X),
$$

with the same prescription for $Y,Z$. Each off-diagonal pair and every difference of two diagonal pairs is $Q$-closed in the free trace algebra by cyclicity. The source's $\sigma_i/2$ Pauli basis has two- and three-generator traces $\delta_{ij}/2$ and $\mathrm i\epsilon_{ij\ell}/4$. With the components of $X,Y,Z$ equal to its scalar vectors, the commutators above identify the components of $\beta_m$ with $\mathrm i\psi_m$ in its vector differential (2.2). The trace polynomial

$$
\bigl((1X)-(2Y)\bigr)(3X)\operatorname{tr}(\beta_2\beta_1^2)
+\text{cyclic}
$$

therefore equals $-\mathcal O_0/16$. Cyclic permutation here rotates the three scalar–fermion pairs together. The cubic trace is already independent of both central fermions since $\operatorname{tr}(\beta_1^2)=0$ and an odd scalar anticommutes with $\beta_1$. Direct matrix multiplication at rank two gives

$$
Q\operatorname{tr}(\beta_2\beta_1^2)
=-2\bigl[(1Z)((1X)-(2Y))+(1Y)(2Z)\bigr].
$$

The right side is a closed product sum in the free trace algebra. The left side requires the two-dimensional colour identity to equal it. This reduces the brane calculation to charge $(1,2,3;0,0)$.

For one flavour let $M_0=\bar\psi\psi$ be the empty meson. Write $\Delta_{\mathrm{BV}}$ for the auxiliary BV Laplacian and $D_r=\{R_0,-\}$ for the action of the empty two-antifield meson defining the relative quotient. The four columns $C_0,\ldots,C_3$ of the [exact primitive](primitive.json) are indexed by antifield number. Here $C_0=M_0^2\operatorname{tr}(\beta_2\beta_1^2)$. Writing $U$ for the recorded preimage under $D_r$, the individual equations are

$$
\begin{aligned}
QC_0+\Delta_{\mathrm{BV}}C_1
  &=-2M_0^2\bigl[(1Z)((1X)-(2Y))+(1Y)(2Z)\bigr],\\
QC_1+\Delta_{\mathrm{BV}}C_2&=0,\\
QC_2+\Delta_{\mathrm{BV}}C_3+D_r U&=0,\qquad QC_3=0 .
\end{aligned}
$$

| Column | $C_0$ | $C_1$ | $C_2$ | $C_3$ | $U$ |
|---|---:|---:|---:|---:|---:|
| Nonzero rational coefficients | 1 | 61 | 184 | 118 | 144 |

The entries of $C_a$ have $3+a$ physical letters, $3-a$ of them fermions. Thus the search terminates with scalar words. At step $a$, split $QC_{a-1}$ by its actual multiset of letters. In each block the columns are the $\Delta_{\mathrm{BV}}$ images of all allowed meson monomials in the search, with $\#M-\#R=2$ and antifield number $a$. At $a=3$ include the $D_r$ images at charge three and antifield number one. Exact column elimination gives the displayed equalities. The [reconstruction](reconstruct.py) recovers every recorded coefficient from the smaller charge sector. In the file, the ordered subsets between square brackets specify the superfield letters in each word. An empty bracket is the empty word. $T,M,P,MM,R$ are the existing trace and four meson types in the [repository differential](../../../../code/holography/bg_complex.py).

## Closure, Berezin image and flavour number

Multiply $C_0+C_1+C_2+C_3$ by $\bigl((1X)-(2Y)\bigr)(3X)$ and add its two cyclic images. This prefactor is even and auxiliary-field independent. Its classical differential vanishes. The sum of its products with the first right side above is zero by graded commutativity, as can also be verified by expanding the four odd traces. The assembled chain has $24,1374,4380,2832$ terms at antifield degrees $0,1,2,3$. Its differential is the negative $D_r$-image of the same combination of the three $U$'s. Direct differentiation of the individual auxiliary endpoints reproduces all **7,944** coefficients of that image. [Assembly](brane.py) · [Independent endpoint calculation](check_contractions.py) · [Formal word counts](brane_checks.json) · [Endpoint and component counts](endpoint_checks.json)

With $\int\exp(\bar\psi\psi)=1$ in the determinant convention, $\int M_0^2=2!$. Berezin integration sets all auxiliary antifields to zero. Applying it to the assembled chain yields $-2!\,\mathcal O_0/16$. A direct calculation in general two-by-two matrix entries reproduces all 624 nonzero component coefficients, including the central-colour subtractions. On traceless matrices there are 81. At $Y=7$, where $Y$ counts physical letters in the boundary complex, the boundary rank is 47. Adjoining this vector raises it to 48.

For any $k\ge2$, place the chain in flavour one and multiply by the squares of the empty diagonal mesons in flavours $2,\ldots,k$. Each flavour then has Berezinian charge two on both sides. The new factors are closed and every contraction between them and flavour one has zero flavour Kronecker delta. The same multiplication sends the displayed $D_r$ preimage to a preimage under the first diagonal $R_0$ in the larger relative complex. The Berezin image is $-(2!)^k\mathcal O_0/16$. The integration map kills relative boundaries, so this image proves non-exactness at each $k$. Extra cohomology in the kernel of integration is compatible with this result. In particular the previous onset of extra one-flavour **index** terms at level 16 permits the threshold class to be present at level 24.

## Cohomology and surjectivity in the charge sector

For traceless two-by-two matrices, invariant colour tensors are generated by the metric and the three-dimensional alternating tensor. Two alternating tensors reduce to a determinant of metrics. Hence products of quadratic traces and at most one cubic trace span the cochains, with the Koszul signs of the actual matrix entries. The [rank calculation](boundary.py) evaluates these products, applies the original superfield differential and eliminates over $\mathbb Q$. Independently, in the colour Cartan grading where an adjoint has weights $-1,0,1$, the weight-zero multiplicity minus the weight-one multiplicity gives the singlet dimension. Both counts agree in every subcharge used below.

| $Y$ | $SU(2)$ cochains | Incoming rank | Outgoing rank | $SU(2)$ cohomology | $U(2)$ cohomology |
|---:|---:|---:|---:|---:|---:|
| 4 | 1 | 0 | 1 | 0 | 1 |
| 5 | 6 | 1 | 5 | 0 | 9 |
| 6 | 53 | 5 | 47 | 1 | 53 |
| 7 | 153 | 47 | 105 | **1** | **183** |
| 8 | 232 | 105 | 123 | 4 | 348 |
| 9 | 226 | 123 | 103 | 0 | 449 |
| 10 | 147 | 103 | 40 | 4 | 412 |
| 11 | 54 | 40 | 14 | 0 | 239 |
| 12 | 15 | 14 | 0 | 1 | 63 |

The free single-trace differential on quadratic words gives 17 closed graviton combinations. In every subcharge up to $(4,4,4)$, adjoining their products to the boundaries spans the full kernel except for one dimension at $Y=7$ and $(4,4,4)$. At $U(2)$ the central letters form a free graded-commutative factor with zero differential because the field variations are commutators. Tensoring with their monomials gives the last column and gives 182 graviton classes at $Y=7$. Every such central or graviton product lifts as its closed centred trace polynomial times the empty meson squares. The threshold cycle provides the missing class. The same construction lifts $\mathcal O_0$ multiplied by any nonzero polynomial in the independent central letters. This establishes surjectivity in the stated sector. The [finite-flavour construction](../stable-lift/README.md) also reaches the distinct higher primaries. Injectivity and the closed-string genus-one Ward coefficient remain open. [Full rational ranks](boundary_ranks.json)

## Replay

Run from this directory with standard-library Python.

~~~sh
python3 boundary.py
python3 reconstruct.py
python3 brane.py
python3 check_contractions.py
~~~
