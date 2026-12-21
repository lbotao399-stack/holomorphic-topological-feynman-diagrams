# The eleven-dimensional Ward quotient at every curvature order

At unit coupling let $S$ be the [simultaneous strict space](../STRONG.md). It requires positive jets and invariance under the ten constant two-form operations $D_i$ in a volume frame. For $k\ge3$ set $T=2k-3$. At integrated weight $5T+10$ consider the two lengths
$$
 m=T+6=2k+3,\qquad m=T+7=2k+4 .
$$
At either length the quotient of $S^m_{5T+10}$ by $D_1\cdots D_{10}$ on positive seeds of weight $5T$ is read **exactly** by the [planar response](README.md#normal-polarizations-and-the-ward-sign) with $2k$ normal first jets, a unit planar form last and $m-2k-1$ planar Hamiltonian vectors.

More explicitly the quotient is the tensor product of

* conjugation invariants of a traceless normal matrix $M$ of degree $2k$,
* alternating balanced $SL_2$-invariant symbols on $m-2k$ planar Hamiltonians with at least three derivatives per slot and total polynomial degree $4k-4+2(m-2k)$.

At action length the planar factor is the line $[p_0,p_1]^{2k+1}$. The whole action quotient has dimension $1+\lfloor k/3\rfloor$ and the normal factor has basis $d^{k-3j}V^j$ for $0\le3j\le k$, with $d=-\operatorname{tr}M^2/2$ and $V=(\operatorname{tr}M^3)^2$. The induced differential is injective on the action quotient. At residual length every closed symbol differs from a boundary by a tenfold product.

## The fixed-length comparison

Use the [support sequence at fixed length](../endpoint.md#fixed-positive-length), replacing the weights $25,35$ there by $5T,5T+10$. The calculation is unchanged. Momentum depth leaves five translations, and the top Čech endpoint has denominator $f_1\cdots f_{10}$ for the coordinates of the constant two-form $f$. Its image is the ordered product of the ten operators. The all-negative row has no shifted degree one. Thus the asserted quotient equals shifted degree zero of the punctured complex.

Here is the uniform orbit calculation at shifts $s=0,1$, with ordinary cochain degree $m+5+s$. In this calculation $s$ denotes the cohomological shift. In the [two weight equations](../STRONG.md#localization-below-the-diagonal), let $n$ be planar length, $r$ the sum of Hamiltonian degrees minus $2n$, $u,c$ the counts of shear and traceless normal letters, $2-j$ the planar translation count, and $a=6-a'$ the complement of shear cohomology degree $a'$. The equations become
$$
 \begin{aligned}
 m&=n+u+c,& D&=m-T-1-s-n-j,\\
 a&=3D-2u,& r&=2T+D-u-j.
 \end{aligned}
$$
Since $0\le a\le6$, one has $0\le D\le6-n-j$ and $r\ge2T-D/2-j>1$. At length zero or one planar transport would require $r=0$ or $1$. At length at least two only $j=0$ occurs by [momentum depth](vanishing.md#translations). For $n=2$ the balanced module at this degree is contained in the binary forms of degree $r+4$, by the [two-slot calculation](../STRONG.md#localization-below-the-diagonal). If $D\le4$ and $a=3D-2u$ then $u+\min(a,6-a)\le7$ whereas $r+4\ge8$. The shear and normal module cannot pair with it.

There remain $n\ge3$, $0\le D\le3$. Apply the [branching and trace sequence](../../third-order/uniqueness/weight25/#stabilizer-cohomology-by-trace-removal). It suffices to test the full matrix module and the preceding term, indexed by $b=0,1$ respectively. A possible scalar on the normal $SL_3$ requires an ordered partition $\lambda=(\lambda_1,\lambda_2,\lambda_3,0,0)$ of $m-n-b=T+1+s+D-b$. With selected positions $i<l$ and complementary triple $k_1<k_2<k_3$ it must satisfy
$$
 i+l-3=a-b,\qquad \lambda_i+\lambda_l=u-b,
 \qquad \lambda_{k_h}+h+2-k_h-\lambda_h=D-u\quad(1\le h\le3).
$$
The last common value follows by summing the three equations.

If $i>1$ then $k_1=1$ forces $D-u=2$. A position $k_h>h$ is now impossible since $\lambda_{k_h}\le\lambda_h$. Hence $(i,l)=(4,5)$, $a-b=6$, $b=0$, $u=0$, $D=2$. Here $a'=0$. The shear-invariant polynomials in the traceless block are exactly the normal polynomials above, in degree $c=T+3+s$.

If $i=1$, then $l=a-b+2$ and $\lambda_1\le u-b\le4$. The [finite branching test](quotient.py) enumerates every resulting triple of integers. The maxima of $|\lambda|+b$ at $D=0,1,2,3$ are respectively $0,1,4,6$. Each is less than the required $T+1+s+D$. This bound is uniform since $T\ge3$.

Consequently at shift zero the only possible entry has $a'=0$, $c=T+3$, $n=m-T-3$ and $r=2T+2=4k-4$. At shift one there is again only $a'=0$ if any entry occurs. Higher sheaf differentials increase $a'$, so none can enter or leave the shift-zero entry. This proves both injectivity and surjectivity of the evaluation on the puncture, with two planar translations.

## Reading the quotient on the integrated symbols

To compare with the five-translation symbol use the [three-normal descent](../rank-four/lift.md#a-nonzero-puncture-contribution) with **arbitrary** linear normal jets. For $f=dw\wedge dz$ their translation images are discarded constants and their $f$ images discarded linear fields. The first $n-1$ hard Hamiltonians are annihilated by $f$. Unbalance the last momentum $p$ by a normal covector. The three linear equations in its components replace the last Hamiltonian successively by a mixed form, a normal vector and a unit planar form. The product of the three nonzero matrix entries has magnitude one in the volume frame. No derivative of a cochain coefficient enters because both parts of the differential vanish at zero imbalance. Thus the two evaluations agree up to the fixed translation orientation. This works identically for three and four hard slots, and polarization gives the claim on the entire normal tensor.

The [filtered restriction](../STRONG.md#signed-elimination-of-the-last-row) intertwines the differential with planar fusion. The [cubic soft calculation](all-orders.md#detecting-a-closed-symbol-by-one-coefficient) shows injectivity at three planar inputs and exactness on closed four-input responses. The positive-slot truncation is legitimate by [the induced differential](vanishing.md#the-induced-bracket-differential). In particular a closed residual can be adjusted to a product and any primitive of the adjusted residual is itself a product. At fourth order one can simultaneously match the [whole four-plane restriction](../rank-four/kernel.md).

## Consequence for the physical series

Choose at each $k\ge3$ a strict action symbol lifting the coefficient from the [scalar recursion](all-orders.md#recursion). The first two corrections are $J,K$. The [edge and subdivision identities](../subdivision.md) and the [constant-form identities](../README.md#the-ten-constant-two-form-actions) keep the strict residual in $S$ at each order. For brackets of two positive corrections the Ward operations commute through the pairing. For a bracket with the classical action the positive relative differential applies. The [normal reduction](reduction.md) makes the planar response depend only on the chosen quotient entries. It vanishes by the scalar equation. Thus **every residual of this sequence lies in the tenfold product image**. The resulting products have not been shown to be boundaries for the classical differential. In particular this does not prove quantization of the unrestricted eleven-dimensional interaction.

Run `python3 -IB quotient.py | cmp - quotient.log` to reproduce the [uniform finite tests](quotient.log).
