# Simultaneous restriction of the six-position cochain

Let $L$ be the Lie algebra of Hamiltonians on the formal plane modulo constants, with translations included. For $E=-pq$ at weight 74, the [upper bound of 3986](../plane-thirteen-three/) improves to
$$
                        \dim H^{13}(L,E)_{74}\le3651 .
$$
On the four-plus-two and three-plus-three projections, the earlier $294+240$ parameters satisfy at least 335 further joint conditions. The two Laurent representatives must have Witt differentials that restrict from the **same polynomial** in six positions. We use only the ordinary Witt differential for these conditions.

## A relative Čech complex

Take the last homogeneous six-transverse cochain $Z$ of the [three-tail comparison](../plane-thirteen-three/#the-equation-below-four-tails), with four tails and zero $5+1$ projection. In the [moment ring](../plane-thirteen-six/#positions-and-restrictions) of weight degree 41 use $B_2$, the submodule supported on at most two centers. Remove the simultaneous mean $c$ of the six positions. For a split $\pi$ into blocks $A,B$ with means $c_A,c_B$, put $x=c_B-c_A$. Denote the tensor product of their collision modules by $F_\pi$. The remaining Čech complex for relative positions can be taken to be
$$
               B_2\ \longrightarrow\ \bigoplus_{\pi} F_\pi[x^{-1}] .                \tag{1}
$$
Indeed the kernel and cokernel of restriction to the sum of the $F_\pi$ are supported on the total collision by the [resultant argument](../plane-thirteen-six/#quotients-on-two-and-three-centers). Away from that collision the split supports are disjoint, and on each one inverting $x$ gives the entire punctured support, including the nilpotent directions. These opens are affine. Equivalently apply the relative Čech construction to the restriction map. On each $F_\pi$ the augmentation on the punctured support is its localization at $x$, while on the kernel and cokernel the punctured part vanishes. Restriction and localization carry the original differential operators by the quotient rule.

Use the [translation calculation at the mean](../plane-thirteen-collision/#centered-differential) in both terms. At total degree thirteen the components are an ordinary positive Witt 1-cochain $A_0$ in the first term and positive Witt 0-cochains $B_\pi$ in the second. Absorbing the common sign in $B_\pi$, the equations are
$$
                  \mathrm d A_0=0,\qquad
                  \mathrm d B_\pi=A_0|_\pi.                       \tag{2}
$$
Projection to the free two-center system keeps exactly the negative $x$ powers of $B_\pi$. This is the quotient of the Laurent module by its polynomial part. In particular the $5+1$ projection vanishes as a cochain after translation, since its positive Witt degree is zero.

Let $h$ be the internal position degree in the two blocks. An internal coefficient times $x^{d-h}$ has total centered degree $d$. Its Witt indices and four distinct nonnegative tail exponents must sum to $10+d$. Thus $A_0$ starts at $d=0$. The Laurent cochain starts at $d=-4$ on the unique tuple $(0,1,2,3)$. Write $b_\pi$ for its coefficient there, with $x^{-4-h}$ understood on the component of degree $h$. All its powers are negative.

## Laurent recurrence

Use the [ordinary differential matrices](../plane-thirteen-collision/jet.py) with the centered power sums $P_j$ and derivations $D_j$ defined [there](../plane-thirteen-collision/#centered-differential). These formulas apply to (1) before imposing any collision equations. In particular centering differentiates the Laurent power by the difference of the two block velocities. For $-3\le d\le3$ the matrix $B_d$ of the zero-increment map from positive Witt degree zero to one has full column rank. Select an equal number of independent rows $I_d$. Clear these components of $A_0$ at each nonnegative $d$ by true global boundaries, retaining all higher increments. Such boundaries change $B_\pi$ by restrictions of polynomials, preserving $b_\pi$.

In increasing $d$, put $Z_d$ equal to the sum of the positive-increment terms in $\mathrm d B_\pi$ obtained from previous degrees. Then
$$
 B_{\pi,d}=-(B_d[I_d])^{-1} Z_d[I_d],\qquad
 (\mathrm d B_\pi)_d=Z_d+B_d B_{\pi,d} .
$$
At $d=0,1,2,3$ after removal of $I_d$, take the columns left free by an independent minor of the zero-increment ordinary differential from degree one to two. Their counts are $0,1,1,1$. At each $d=1,2,3$ retain that one coordinate of $\mathrm dB_\pi$ and denote it by $R_{\pi,d} b_\pi$. Its global counterpart in $A_0$ will be denoted by $G_d$. In particular $b_{51}=0$ implies $G_d|_{51}=0$. For $h>d$ the corresponding component of $R_{\pi,d} b_\pi$ must vanish, since a polynomial of degree $d$ cannot restrict to a negative $x$ power.

If all $b_\pi=0$, all negative powers vanish. Indeed the recurrence runs through every $d<h$, since on the remaining two splits $h\le3$, and the $5+1$ projection already vanishes. The [pure collision test](../plane-thirteen-collision/) then removes the remaining class. It suffices to bound the dimension of the allowed tuples $b_\pi$.

### Split coefficients

The [extra weight divisibility](../plane-thirteen-three/#consequence-on-the-two-remaining-projections) holds also in (1). The Koszul and Čech comparison is linear in the weight polynomial ring before applying Witt fields. Multiplying the lower weight active representative by the block product therefore multiplies its first-active moment representative by the same product. Passing to the negative powers and taking the indicated coefficient commutes with it.

For $4+2$, write $v$ for the quartet weight degree. Use odd $11\le v\le39$ by the previous projection bounds. Use $T_4$ in degree $v-4$ multiplied by the four weights. For the pair with weights $z,-z$ take their product times $z^{39-v}$. The [calculation](seeds.py) forms quartet polynomials from products of
$$
                         S_{i,k}=\sum_l \xi_l^i u_l^k ,
$$
where the $\xi_l$ are relative to their own block mean. At odd weight the only proper split needed is $3+1$. Its restriction rank attains the [character difference](../plane-witt-blocks.md#the-symmetric-moment-quotient) in every internal degree, and the kernel tested at generic quartet weights attains the full collision dimension. These two ranks give bases over the rationals using minors invertible at 251. The internal $D_j$ acts by
$$
 D_jS_{i,k}=(i+(j+1)k)S_{i+j,k}
                 -\frac i4 P_{j+1}S_{i-1,k}
$$
with block powers $P_j$. Differentiating the product of weights adds multiplication by $(j+1)P_j$.

For $3+3$, take even weight degree $6\le v\le32$ on the first triple. In each triple let $e_i$ denote elementary symmetric functions in its weights. In $T_3$ at degree $q$ the basis is
$$
       S_{1,2}^{\,h} e_2^r e_3^{s+1},
       \qquad h=0,1,\qquad 2r+3s=q-3-2h,\quad r,s\ge0 .
$$
These vanish on the pair with a singleton, are independent on the generic triple, and attain the [triple count](../plane-witt-blocks.md#images-with-at-least-two-positions). Take $q=v,38-v$ respectively, with one extra $e_3$ on the second triple. Internally $D_1e_2=-2S_{1,2}$ and $D_1e_3=0$. All terms of internal degree two vanish on either triple. Include the exchanged assignment with sign $(-1)^{d-h}$ from the Laurent power, where $h$ now denotes the sum of both internal degrees.

For clarity, after factoring out the powers of $x$ the two means are $\alpha=-|B|/6,\ \beta=|A|/6$. For block $C$ use $\gamma_A=\alpha,\ \gamma_B=\beta$ and put
$$
 V_{C,j}=\sum_{k=0}^j\binom jk\gamma_C^{j-k}P_{C,k},
 \qquad P_{C,0}=|C|.
$$
The global $P_j$ is $V_{A,j}+V_{B,j}$. On a term of degree $d$ and internal degree $h$ the global $D_j$ is
$$
 \sum_{C=A,B}\sum_{k=0}^j\binom{j+1}{k+1}\gamma_C^{j-k} D_{C,k}
     +(d-h)\left(\frac{V_{B,j+1}}{|B|}-\frac{V_{A,j+1}}{|A|}\right).
$$
Here $D_{C,0}$ counts both weight and internal degree in the block. This follows by differentiating each centered position and $x^{d-h}$ before setting $x=1$. The conditions $h>d$ at $d=1,2$ leave at most 294 and 240 coordinates respectively. Solve a maximal independent minor at 251, retaining the free coordinates even if other rational equations would further restrict them.

## The global coefficients

For $G_d$ use the simultaneous invariants on six centered positions in weight degree 41. Its restriction to $5+1$ vanishes, so for $d=1,2,3$ we can write
$$
                      G_d=\left(\prod_{i=1}^6 u_i\right) g_d
$$
with $g_d$ of weight degree 35. This follows by the following two independent rank bounds. Test the product on the full collision and the two nonsingleton splits at weights with all $u_i\ne0$, where the product can be omitted. Test the $5+1$ restriction on degree 41 by the [same invariant columns](../plane-thirteen-five/split.py). The [ranks](check.log) are
$$
\begin{array}{c|rrr}
d & \text{product} & 5+1 & \dim M_{6,d,41}^{S_6}\\\hline
1&672&487&1159\\
2&1401&1038&2439\\
3&2262&1689&3951
\end{array}
$$
The last column is the cycle-index dimension. The first map lands in the kernel of the second and the two ranks exhaust the dimension, proving the assertion without dividing by a possible zero divisor in the global ring.

On both remaining splits cancel the product at generic weights. Write $E_d$ for the simultaneous restriction on $g_d$. The equations are
$$
             E_d g_d=\left(\frac{R_{\pi,d} b_\pi}{\prod_i u_i}\right)_{\pi=42,33}.
                                                                    \tag{3}
$$
The restrictions are evaluated with nilpotent internal positions retained. On the right the pair contributes $z^{39-v}$ and in the triple pair the two basis factors now have powers $e_3^s$ and $e_3^{s+1}$.

### Rational ranks of the left sides

Use [exact integer elimination](exact.py) on the coefficients of the generic polynomial identities. The pure weight factors can be taken as products of elementary symmetric functions by Newton identities. The mixed factors are the same $S_{i,k}$ on all six centered positions. Use centers $-1,2$ and $-1,1$ respectively, which amounts to a nonzero homogeneous rescaling of the relative and internal positions. For the two triples use independent square-zero parameters $S_{1,2}$ on the two generic triples. On each triple the weight cubic $t^3+e_2t-e_3$ reduces the higher powers.

For the quartet let $Q(t)=t^4+a t^2-bt+c$ be its weight polynomial. With distinct generic roots, the centered linear moment solutions are
$$
               \xi_i=\frac{z u_i+w}{Q'(u_i)} .
$$
In this calculation $z,w$ are independent tangent variables. The fourth weight parameter is the square of a pair weight. Put $\Delta=\prod_i Q'(u_i)$ and
$$
 L_k=\Delta\sum_i\frac{u_i^k}{Q'(u_i)^2},\qquad
 K_k=\Delta^2\sum_i\frac{u_i^k}{Q'(u_i)^3}.
$$
For $T$ multiplication by $t$ modulo $Q$ and $C$ the adjugate of $Q'(T)$, these are the $t^3$ coefficients of $T^kC(1)$ and $T^kC^2(1)$ by interpolation. The remaining moment equations of degrees two and three are
$$
 L_3z^2+2L_2zw+L_1w^2=0,\qquad
 K_4z^3+3K_3z^2w+3K_2zw^2+K_1w^3=0 .
$$
The graded dimensions are $1,2,2,1$. Eliminate $w^2$ in degree two by $L_1\ne0$ generically. In degree three the row
$$
                 (4a^2-16c,-4ab,3b^2,-8bc)
$$
on $(z^3,z^2w,zw^2,w^3)$ annihilates both multiples of the quadratic and the cubic, as checked by polynomial identities. It is nonzero generically, hence detects the full last degree. Clearing denominators and taking all polynomial coefficients now gives the [rational ranks](exact.log) $622,1107,1444$ respectively.

### Joint rank

At 251 take generic evaluation rows for (3). The ranks on the left attain the preceding exact values. In particular an independent minor identifies the entire rational image on the test rows. Thus taking the left kernels modulo 251 is valid for a lower bound on the number of rational conditions on $b_\pi$. Equivalently take the joint rank before eliminating $g_d$ and subtract the proven rational rank of the left side. Multiple occurrences of the same $b_\pi$ use identical lifted coordinates. The [replay](check.py) gives
$$
\begin{array}{c|rrr|rr}
 d&\text{rows}&\text{columns of }E_d&\operatorname{rank}E_d&
      \text{conditions}&\text{cumulative rank}\\\hline
 1&1740&672&622&192&192\\
 2&2650&1926&1107&139&309\\
 3&2980&4379&1444&35&335
\end{array}
$$
The sampled weights lift with their block traces zero. The moment reductions at these weights have the regular sequence dimensions, so the selected independent rows lift. All basis changes between power sums and elementary symmetric functions use only degrees through six. Consequently the two split projections together contribute at most $534-335=199$. With the [previous terms](../plane-thirteen-three/),
$$
                      (23+792)+(14+96+203)+2324+199=3651 .
$$
This upper bound gives no nonzero lower bound on the plane cohomology.

Run with Python, NumPy and python-flint.
~~~sh
python3 -IB exact.py | cmp - exact.log
python3 -IB check.py | cmp - check.log
~~~
